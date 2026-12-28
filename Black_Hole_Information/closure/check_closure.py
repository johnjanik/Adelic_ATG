"""Finite cross-checks for BHI-08, using NumPy. Run from this folder."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, log, log2, lcm
import unittest

import numpy as np
import closure as c


def slice_data(q):
    k = q//2
    sets = list(map(set,combinations(range(q), k)))
    dist = np.array([[len(x-y) for y in sets] for x in sets])
    rank = np.array(c.mult(q))
    kernel = np.array(c.kernels(q),dtype=float)[:,dist]
    return dist,rank,kernel


def entropy(rho):
    v = np.linalg.eigvalsh(rho)
    return -sum(x*log(x) for x in v if x > 1e-14)


def degree_walk(q,j):
    """Recover B_j directly from orthogonal distance polynomials."""
    k = q//2
    v = np.asarray(c.johnson(q)[0],dtype=float)
    m = np.array(c.kernels(q),dtype=float)
    return (m*(m[j]*v)) @ m.T * (np.array(c.mult(q),dtype=float)/comb(q,k))


class Pointer(unittest.TestCase):
    def test_four_unit_phases(self):
        self.assertEqual(c.pointer([-1,1,1,1],1),(.5,.25,1))
        for v in (3,5,7):
            self.assertEqual(c.pointer([-1,1,1,1],v),(.5,.25,0))
        for v in range(1,8,2):
            self.assertEqual(c.pointer([1,-1,1,-1],v),(0,0,1 if v%4==1 else -1))

    def test_exact_finite_pointer_lists(self):
        def corrected(unit,a,b):
            return (unit*pow(3,-a,8)*pow(5,-b,8))%8
        for a,b in product(range(4),repeat=2):
            self.assertEqual({corrected(u,a,b) for u in (1,3,5,7)}, {1,3,5,7})
            for u,i,j in product((1,3,5,7),range(-2,3),range(-2,3)):
                self.assertEqual(corrected(u,a,b),
                    corrected(u*pow(3,i,8)*pow(5,j,8),a+i,b+j))

    def test_depth_approximants(self):
        # Simultaneously target the two independent signs on 3 and 5.
        v = np.arange(1,30001)[:,None]*np.log2([3,5])
        for shift in ([.5,0],[0,.5]):
            err = v-np.array(shift)
            angle = np.max(np.abs(err-np.rint(err)),axis=1)
            self.assertLess(angle.min(), .01)

    def test_return_defect(self):
        # Explicit trace projection onto matrices constant in the pointer.
        z=np.diag([-1,1,1,1])
        u=np.block([[np.eye(4),np.zeros((4,4))],[np.zeros((4,4)),z]])
        v=np.kron([[0,0],[1,0]],np.eye(4))
        def retain(a):
            return np.kron(np.trace(a.reshape(2,4,2,4),axis1=1,axis2=3)/4,np.eye(4))
        a=u@v@u
        out=retain(u@retain(a)@u)
        np.testing.assert_allclose(out,.25*v)
        self.assertAlmostEqual(np.vdot(v,v-out),np.linalg.norm(a-retain(a))**2)


class Spectral(unittest.TestCase):
    def test_projections(self):
        for q in (3,5,7,9):
            dist,ranks,m=slice_data(q)
            d=len(dist)
            E=m*ranks[:,None,None]/d
            np.testing.assert_allclose(sum(E),np.eye(d),atol=2e-13)
            np.testing.assert_allclose(E@E,E,atol=2e-13)
            for i in range(q//2+1):
                self.assertAlmostEqual(m[i,dist==1][0],1-float(c.deficit(q,i)))
                for h in range(q//2+1):
                    np.testing.assert_allclose((dist==h)@E[i],
                        c.johnson(q)[i][h]*E[i],atol=2e-13)

    def test_conditional_spectrum_and_bounds(self):
        for q in (3,5,7,9):
            dist,r,m=slice_data(q)
            d=len(dist)
            rho=c.LAM**dist/d
            for j,mat in enumerate(m):
                output=c.output(q,c.kernels(q)[j])
                expected=np.repeat(np.array(output)/d,r)
                np.testing.assert_allclose(np.linalg.eigvalsh(mat*rho),
                                           np.sort(expected),atol=1e-13)
                gain=entropy(mat*rho)-entropy(rho)
                self.assertAlmostEqual(gain,c.loss(q,output))
                delta=float(c.deficit(q,j))
                self.assertLessEqual(c.lower(q)*delta, gain+2e-12)
                self.assertGreaterEqual(c.upper(q)*delta, gain-2e-12)

    def test_ternary_argument(self):
        # q=7, two mixed triples and one specified leftover bit.
        for row in c.kernels(7):
            m=np.array([[float(row[(a!=u)+(b!=v)]) for u,v in product(range(3),repeat=2)]
                        for a,b in product(range(3),repeat=2)])
            p=np.fft.fft2(m[0].reshape(3,3))/9
            self.assertLess(abs(p.imag).max(),1e-12)
            self.assertGreater(p.real.min(),-1e-12)
            np.testing.assert_allclose(p[1],p[2],atol=1e-12)
            np.testing.assert_allclose(p[:,1],p[:,2],atol=1e-12)
            self.assertAlmostEqual(p.real[1:].sum(),2*(1-float(row[1]))/3)
            base=((1-c.LAM)*np.eye(3)+c.LAM*np.ones((3,3)))/3
            rho=np.kron(base,base)
            self.assertGreaterEqual(entropy(rho*m)-entropy(rho)+1e-12,
                                    2*p.real[1:].sum()*c.TRIPLE)

    def test_extension_and_concavity(self):
        rng=np.random.default_rng(8)
        for q,big in ((5,9),(7,15),(15,31)):
            for _ in range(20):
                weights = rng.integers(1,21,size=big//2+1).tolist()
                d = sum(w*c.deficit(big,j) for j,w in enumerate(weights))/sum(weights)
                v = np.average([a for _,a in c.extremes(q,big)],axis=0,weights=weights)
                best,i,j,t = c.minimum(q,big,d)
                self.assertEqual((1-t)*c.deficit(big,i)+t*c.deficit(big,j),d)
                self.assertLessEqual(best,c.loss(q,v)+1e-12)
                self.assertLessEqual(c.minimum(q,q,d)[0],best+1e-12)

    def test_transitions_and_bandwidth(self):
        for q in (5,7,15,31):
            r=np.array(c.mult(q))
            for j in range(q//2+1):
                B=degree_walk(q,j)
                np.testing.assert_allclose(B.sum(axis=1),1,atol=1e-9)
                self.assertGreater(B.min(),-1e-9)
                np.testing.assert_allclose(r[:,None]*B,r*B.T,atol=1e-8)
                self.assertLess(np.triu(np.abs(B),j+1).sum(),1e-9)

    def test_first_degree_conditional_moments(self):
        for q in (5,7,15,31):
            x=1-np.array([float(c.deficit(q,j)) for j in range(q//2+1)])
            a=c.size(q)[1]
            B=degree_walk(q,1)
            W=q*(x[None,:]-x[:,None])
            np.testing.assert_allclose((B*W).sum(axis=1),-q*q/a*x,atol=1e-8)
            np.testing.assert_allclose((B*W**2).sum(axis=1),
                                       q**3*(2+(q-2)*x)/a**2,atol=1e-7)

    def test_dephasing_threshold(self):
        for q in range(3,30,2):
            self.assertEqual(Q(1,q)-Q(1,q+2),Q(2,q*(q+2)))
            p=1/q
            gain=c.loss(q,[(1-p)*v+p for v in c.base(q)])
            self.assertGreaterEqual(gain,c.lower(q)*p-1e-13)
            self.assertLessEqual(gain,p*c.loss(q,[1.]*(q//2+1))-p*log(p)-(1-p)*log(1-p))

    def test_analytic_constants(self):
        self.assertAlmostEqual(c.LOW,.006606025704659,14)
        self.assertAlmostEqual(c.HIGH,.006620662553838,14)
        self.assertAlmostEqual(c.LOW,sum(c.LAM**j/(2*j*(2*j-1)) for j in range(1,25)))
        self.assertAlmostEqual(c.HIGH,sum(c.LAM**j/(2*(2*j-1)) for j in range(1,25)))
        self.assertGreater(c.TRIPLE,0)

    def test_table_high_precision(self):
        # Re-evaluate the entries quoted in the PDF from rational kernels
        # and independent incidence sums, using 44 decimal digits.
        with localcontext() as ctx:
            ctx.prec=44
            ell=1
            v=D(0)
            for i in range(1,113):
                ell=lcm(ell,i)
                v += D(1)/D(i*(i+1)*ell)
            z=1/(24*v*v)**2
            def dec(p):
                return D(p.numerator)/p.denominator
            def eig(k,j,h):
                return sum((-1)**(h-b)*comb(k-b,h-b)*comb(k-j,b)*
                           comb(k+1-j+b,b) for b in range(h+1))
            n=31
            k=n//2
            mat=[[eig(k,j,h)*z**h for h in range(k+1)] for j in range(k+1)]
            def info(values):
                return sum(y*y.ln()*r for y,r in zip(values,c.mult(n)))/comb(n,k)
            initial=info([sum(row) for row in mat])
            for big in (31,127):
                u=big//2
                values=[]
                for j in range(u+1):
                    co=[D(eig(u,j,h))/D(comb(u,h)*comb(u+1,h)) for h in range(k+1)]
                    values.append([sum(x*y for x,y in zip(row,co)) for row in mat])
                for gap in (Q(1,n),Q(1,4),Q(3,4)):
                    best,_,_,_=c.minimum(n,big,gap)
                    possible=[]
                    for i,a in enumerate(values):
                        p=c.deficit(big,i)
                        if p==gap:
                            possible.append(initial-info(a))
                        if p>=gap:
                            break
                        for j,b in enumerate(values):
                            q=c.deficit(big,j)
                            if q<=gap:
                                continue
                            t=dec((gap-p)/(q-p))
                            possible.append(initial-info([(1-t)*x+t*y for x,y in zip(a,b)]))
                    self.assertAlmostEqual(float(min(possible)),best,13)


class Visits(unittest.TestCase):
    def test_gate_table(self):
        for gate in c.GATES.values():
            self.assertEqual(sorted(gate),list(range(8)))
            for a,b in enumerate(gate):
                self.assertEqual(a//4+a%2,b//4+b%2)

    def test_clean_promised_subspace(self):
        for w in product((0,1),repeat=4):
            path=c.trajectory(w)
            self.assertEqual(len(path),11)
            for state,cb,phase in path:
                self.assertEqual(state.count('1')+int(cb[0]),sum(w))
            if sum(w) not in (1,2,3):
                self.assertNotEqual(cb,"00")
                continue
            expected=''.join(str(bit ^ (sum(w)==2)) for bit in w)
            self.assertEqual((state,cb,phase),(expected,"00",-1 if sum(w)==2 else 1))

    def test_route_quotient(self):
        for t,n in enumerate((5,30,162,684),start=7):
            lists=set(c.routes(4,t))
            self.assertEqual(len(lists),n)
            for r in lists:
                self.assertEqual(r,c.canonical(r))
                self.assertLessEqual(r,c.canonical(r[::-1]))
                self.assertEqual(len(set(r[r.index(3):])),4)
        self.assertIn(c.ROUTE,c.routes(4,11))

    def test_read_budgets_with_shared_record(self):
        # Six balanced inputs, using the first original bit as common advice.
        sample={w:c.trajectory(w) for w in product((0,1),repeat=4) if sum(w)==2}
        wires=[]
        for t,i in enumerate(c.ROUTE):
            if t+1 < len(c.ROUTE):
                wires.append({w:v[t][1][0] for w,v in sample.items()})
            if i in c.ROUTE[t+1:]:
                wires.append({w:v[t][0][i] for w,v in sample.items()})
        def depth(values):
            for b in range(4):
                for idx in combinations((1,2,3),b):
                    table={}
                    for w,val in values.items():
                        key=tuple(w[j] for j in (0,)+idx)
                        if table.setdefault(key,val)!=val:
                            break
                    else:
                        return b
        depths=[depth(v) for v in wires]
        for t in range(4):
            self.assertGreaterEqual(5-log2(6)+sum(x>t for x in depths),4/(4*t+1))
        self.assertGreaterEqual(sum(depths),c.query_floor(4,1))

    def test_grid_moduli(self):
        for n in range(2,130):
            self.assertGreater(lcm(*c.moduli(n)),n)
            for x in range(-n,n+1):
                self.assertEqual(c.zero(x,n),x==0)

    def test_guards(self):
        for n in (4,6,8):
            for word in product((0,1),repeat=n):
                for t in range(1,n):
                    for i in range(t):
                        good=all(2*sum(word[a:i]) >= i-a for a in range(i))
                        good &= all(2*sum(word[i+1:b]) <= b-i-1 for b in range(i+2,t+1))
                        self.assertEqual(good,c.guard(word,i,t))

    def test_prefix_program(self):
        count=0
        for n in range(2,13,2):
            for w in product((0,1),repeat=n):
                if abs(sum(w)-n//2) <= 1:
                    count += 1
                    target=tuple(bit ^ (sum(w)==n//2) for bit in w)
                    self.assertEqual(c.cross(w),target)
        self.assertEqual(count,sum(comb(n,n//2)+2*comb(n,n//2-1) for n in range(2,13,2)))


if __name__=="__main__":
    unittest.main()
