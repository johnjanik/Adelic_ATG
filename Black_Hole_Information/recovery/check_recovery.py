"""Independent finite checks for BHI-03. The matrix checks require NumPy."""
import csv
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import asin, comb, cos, sin, sqrt
from operator import xor
from pathlib import Path
import unittest
import numpy as np

import recovery as rec


def close(a,b):
    np.testing.assert_allclose(a,b,atol=3e-9,rtol=1e-9)


def words(n,k):
    return [sum(1<<i for i in sub) for sub in combinations(range(n), k)]


def affine_orbits(n, polynomial):
    # Translation and multiplication by a primitive element generate AGL(1,n).
    def times_x(a):
        return (2*a)^polynomial if 2*a >= n else 2*a
    labels = [1]
    for _ in range(n-2):
        labels.append(times_x(labels[-1]))
    assert sorted(labels)==list(range(1,n)) and times_x(labels[-1])==1
    todo = {sum(1<<i for i in sub) for sub in combinations(range(n),n//2)
            if reduce(xor,sub)==0}
    result = []
    while todo:
        orbit = set()
        x = todo.pop()
        for _ in range(n-1):
            for b in range(n):
                orbit.add(sum(1<<(i^b) for i in range(n) if x>>i&1))
            x = sum(1<<times_x(i) for i in range(n) if x>>i&1)
        assert len(orbit-todo)==1
        todo -= orbit
        result.append(orbit)
    return result


def commutant(ops):
    d = len(ops[0])
    eye = np.eye(d)
    rows = np.vstack([np.kron(a,eye)-np.kron(eye,a.T) for a in ops])
    vals,vecs = np.linalg.eigh(rows.T@rows)
    return vecs[:,vals<1e-9].T.reshape(-1,d,d)


def conditional_supports(n,k):
    # On each weight of n+1, the distance-one adjacency has as many
    # eigenvalues as there are permutation orbits of ordered word pairs.
    # Its polynomials exhaust the invariant matrices on that shell.
    # Only the diagonal occupation blocks contribute after the slice.
    xs = words(n,k)
    projectors = []
    for b in (0,1):
        ys = words(n+1,k+b)
        adj = np.array([[(x^y).bit_count()==2 for x in ys] for y in ys],float)
        eig,u = np.linalg.eigh(adj)
        row = [ys.index(x+(b<<n)) for x in xs]
        vals = np.unique(eig.round(7))
        assert len(vals)==min(k+b,n+1-k-b)+1
        for value in vals:
            w = u[row][:,np.isclose(eig,value,atol=1e-8)]
            projectors.append(w@w.T)
    seen = set()
    for mask in range(1,1<<len(projectors)):
        gram = sum(p for j,p in enumerate(projectors) if mask>>j&1)
        lam,rot = np.linalg.eigh(gram)
        u = rot[:,lam>1e-8]
        key = np.rint(1e6*(u@u.T)).astype(int).tobytes()
        if not u.shape[1] or key in seen:
            continue
        seen.add(key)
        yield [u.T@(np.array([(x>>i)&1 for x in xs])[:,None]*u) for i in range(n)]


def gamma_pairs(q):
    pauli_x = np.array([[0,1],[1,0]],complex)
    pauli_y = np.array([[0,-1j],[1j,0]])
    pauli_z = np.diag([1,-1])
    return [reduce(np.kron, [pauli_z]*i+[p]+[np.eye(2)]*(q-i-1))
            for i in range(q) for p in (pauli_x,pauli_y)]


class Checks(unittest.TestCase):
    def test_pair_ranks(self):
        for n in range(4,15,2):
            xs = {x for x in words(n,n//2) if not x&1}
            counts = [sum((x&3)==0 for x in xs)]
            unequal = [x for x in xs if (x&3)==2]
            images = [((1<<n)-1)^x^3 for x in unequal]
            self.assertEqual(set(images),set(unequal))
            self.assertTrue(all(x!=y for x,y in zip(unequal,images)))
            counts.extend([len(images)//2]*2)
            self.assertEqual(tuple(counts),rec.multiplicities(n))
        for p in (2,3,5,7,11):
            for a in (1,2,3):
                m = p**a
                self.assertEqual((comb(2*m,m)//2)%p,1)

    def test_affine_pair_recovery(self):
        for n,poly in [(8,0b1011),(16,0b10011)]:
            orbits = affine_orbits(n,poly)
            counts = rec.affine(n)
            self.assertEqual(sum(map(len,orbits)),counts.words)
            self.assertEqual(len(orbits),counts.orbits)
            fixed = sum((((1<<n)-1)^next(iter(o))) in o for o in orbits)
            self.assertEqual(fixed,counts.fixed)
            m = n//2
            # The Gram identities for all four unnormalized branches.
            for i,j in combinations(range(n),2):
                mask = (1<<i)|(1<<j)
                seen = set()
                for orbit in orbits:
                    count = [0]*4
                    for x in orbit:
                        rest = x&~mask
                        self.assertNotIn(rest,seen)
                        seen.add(rest)
                        count[(x>>i&1)+2*(x>>j&1)] += 1
                    for z,k in enumerate(count):
                        self.assertEqual(k*n*(n-1),len(orbit)*m*(m-(z in (0,3))))

    def test_charged_edges(self):
        # Each bit of the masks stands for one distinct edge qubit.
        for r in (5,9,13,21):
            x,z = [0]*r,[0]*r
            for k,(i,j) in enumerate(combinations(range(r),2)):
                if j-i > r//2:
                    i,j = j,i
                x[i] |= 1<<k
                z[j] |= 1<<k
            for i in range(r):
                self.assertEqual(z[i].bit_count()%2,0)
                self.assertFalse(x[i]&z[i])
                for j in range(i):
                    self.assertEqual(((z[i]&x[j])^(x[i]&z[j])).bit_count(),1)
        # Exhaust all group states with up to five physical pairs.
        for l in range(1,6):
            patterns = list(product(range(4),repeat=l))
            kept = sum(any(a in (1,2) for a in x) for x in patterns)
            self.assertEqual(kept,4**l-2**l)
            for x in patterns:
                hit = [i for i,a in enumerate(x) if a in (1,2)]
                if hit:
                    y = list(x)
                    y[hit[0]] ^= 3
                    self.assertEqual(hit,[i for i,a in enumerate(y) if a in (1,2)])
                    self.assertEqual(sum(i.bit_count() for i in x),sum(i.bit_count() for i in y))

    def test_rotations(self):
        # Represent the four group planes for q=2 by eight Clifford matrices.
        gamma = gamma_pairs(4)
        eye = np.eye(16)
        for r,b in ((21,5),(41,10),(81,20)):
            for losses in product(range(5),repeat=4):
                if sum(losses)>4:
                    continue
                u = eye
                for h,lost in enumerate(losses):
                    angle = asin(sqrt(lost/b))
                    u = (cos(angle/2)*eye+sin(angle/2)*gamma[2*h+1]@gamma[2*h])@u
                close(u@u.conj().T,eye)
                for h,lost in enumerate(losses):
                    a = asin(sqrt(lost/b))
                    close(u@gamma[2*h]@u.conj().T,cos(a)*gamma[2*h]+sin(a)*gamma[2*h+1])
                self.assertLessEqual(2*np.linalg.norm(u-eye,2),rec.near_full(r,16,2)[3]+1e-10)

    def test_cut_and_clean_bit(self):
        for n,s in product((4,6,8,10),(-1,1)):
            m = n//2
            # Lost bit i and retained j are the first two bits.
            def circuit(bits):
                anc = m%2
                for a in bits:
                    anc ^= a
                changed = tuple(b^anc for b in bits)
                phase = s**anc
                for a in reversed(changed):
                    anc ^= a
                self.assertEqual(anc^(m%2),0)
                return changed, phase
            for i,j in product(range(2),repeat=2):
                for bits in product(range(2),repeat=n-2):
                    if sum(bits)+i+j==m:
                        y,z = circuit(bits)
                        if i==j:
                            self.assertEqual((y,z),(bits,1))
                        else:
                            self.assertEqual((y,z),(tuple(1-a for a in bits),s))
            minor = np.zeros((4,4))
            for j in (0,1):
                tail = (1,)*(m-1-j)+(0,)*(m-2+j)
                for k in (0,1):
                    out,phase = circuit((k,)+tail)
                    minor[2*out[0]+k,2*j+int(out[1:]!=tail)] = phase
            close(minor@minor.T,np.eye(4))

    def test_conserving_schedule(self):
        identity = np.arange(5)
        def three(a,b,c):
            perm = identity.copy()
            perm[[a,b,c]] = [b,c,a]
            return perm
        a,b = three(0,1,2),three(2,3,4)
        for u,v in product((0,1),repeat=2):
            x,y = (a if u else identity),(b if v else identity)
            close(x[y[np.argsort(x)[np.argsort(y)]]],three(0,3,2) if u*v else identity)
        for width in (2,4,6,8):
            perm = list(range(1<<width))
            mask = (1<<width)-1
            for src in words(width,width//2):
                dst = src^mask
                if src>dst:
                    continue
                path = []
                node = src
                ones = [i for i in range(width) if src>>i&1]
                zeros = [i for i in range(width) if not (src>>i&1)]
                for i,j in zip(ones,zeros):
                    other = node^(1<<i)^(1<<j)
                    path.append((node,other))
                    node = other
                for first,second in path+path[:-1][::-1]:
                    self.assertEqual((first^second).bit_count(),2)
                    self.assertEqual(first.bit_count(),second.bit_count())
                    perm[first],perm[second] = perm[second],perm[first]
            for x,y in enumerate(perm):
                self.assertEqual(y,x^mask if x.bit_count()==width//2 else x)
        for first,second in product((0,1),repeat=2):
            before = first,second
            carry = 0
            first,carry = carry,first
            second,carry = carry,second
            first,carry = carry,first
            self.assertEqual((second,first),before)
            self.assertEqual(carry,0)

    def test_no_signalling_cut(self):
        for n in (4,6,8):
            # Two inputs differ by swapping i=0 with k=2. j=1 and ell=3
            # are on the receiving side, with any other desired sites.
            x = 1 + 2 + sum(1<<i for i in range(4,n//2+2))
            y = x^5
            self.assertEqual(x.bit_count(),n//2)
            self.assertEqual(y.bit_count(),n//2)
            self.assertEqual(x&~5,y&~5)
            self.assertNotEqual((x^(x>>3))&1,(y^(y>>3))&1)

    def test_all_small_extensions(self):
        for n in (5,6):
            for k in range(1,n//2+1):
                count = 0
                for generators in conditional_supports(n,k):
                    count += 1
                    mats = commutant(generators)
                    self.assertGreaterEqual(len(mats),1)
                    for i,x in enumerate(mats):
                        for y in mats[:i]:
                            close(x@y,y@x)
                self.assertGreaterEqual(count,2)

    def test_nine_record_source(self):
        logical = np.zeros((64,3))
        for d in (1,2,3):
            orbit = {(1<<i)|(1<<((i+d)%6)) for i in range(6)}
            logical[list(orbit),d-1] = 1/sqrt(len(orbit))
        gauge = np.eye(8)[:,[1,2,4]]
        w = np.kron(gauge,logical)
        close(w.T@w,np.eye(9))
        for j in range(9):
            ids = np.arange(512)
            b0,b1 = [w[((ids>>j)&1)==b] for b in (0,1)]
            close(b0.T@b1,0)
            d = b1.T@b1
            close(np.trace(d)/9,1/3)
            for k,l in product(range(3),repeat=2):
                a = np.kron(np.eye(3),np.eye(3)[[k]].T@np.eye(3)[[l]])
                close(d@a,a@d)

    def test_relative_haar(self):
        for n in (4,6,8):
            path = [(i,i+1) for i in range(n-1)]
            star = [(0,i) for i in range(1,n)]
            for edges in (path,star,path+[(0,n-1)]):
                counts = np.bincount([rec.edge_signs(n,edges,t) for t in range(1<<len(edges))],
                                     minlength=2**n)
                for x,k in enumerate(counts):
                    self.assertEqual(k,0 if x.bit_count()%2 else 2**(len(edges)-n+1))
                xs = words(n,n//2)
                signs = np.array([[(-1)**((x&t).bit_count()) for x in xs]
                                  for t in np.flatnonzero(counts)])
                avg = signs.T@signs/signs.shape[0]
                for c in (Fraction(0),Fraction(1,3),Fraction(99,100),Fraction(1)):
                    _,bias,dist = rec.phase_test(n,c)
                    matrix = avg*np.array([[float(c)**((x^y).bit_count()) for x in xs] for y in xs])
                    f = np.eye(len(xs))[::-1]
                    close(matrix,np.eye(len(xs))+float(bias)*f)
                    close(sum(abs(np.linalg.eigvalsh(matrix-np.eye(len(xs))-f)))/(2*len(xs)),float(dist))

    def test_measured_sign(self):
        for n in (4,6):
            words_n = np.arange(2**n)
            weights = np.array([int(x).bit_count() for x in words_n])
            balanced = weights==n//2
            rho = (2/3)**(n-weights)*(1/3)**weights
            f = np.eye(len(weights))[::-1]
            g = f*balanced
            for s in (-1,1):
                mix = np.zeros_like(f,dtype=complex)
                for outcomes in product((1,-1),repeat=n):
                    if np.prod(outcomes)!=s:
                        continue
                    v = reduce(np.kron,[np.array([1,e*np.exp(-0.71j)])/sqrt(2)
                                        for e in outcomes])
                    close(np.dot(abs(v)**2,rho),2**(-n))
                    mix += np.outer(v,v.conj())*2**(1-n)
                avg = mix*(weights[:,None]==weights[None,:])
                close(avg,(np.eye(len(weights))+s*g)/2**n)
                p = np.trace(mix[np.ix_(balanced,balanced)])
                close(p,comb(n,n//2)/2**n)
                close(mix[np.ix_(balanced,balanced)]/p,
                      (np.eye(balanced.sum())+s*g[np.ix_(balanced,balanced)])/balanced.sum())
                h = 2.0**(-weights/2)
                post = avg*np.outer(h,h)
                close(np.trace(post),(3/4)**n)
                close(post/np.trace(post),np.diag(rho)+s*(2/9)**(n//2)*g)

    def test_arithmetic_transpose(self):
        rho = np.diag([2/3,1/3])
        x = np.array([[0,1],[1,0]])
        for n in (2,4,6):
            eye = np.eye(2**n)
            balanced = np.array([v.bit_count()==n//2 for v in range(len(eye))])
            g = eye[::-1]*balanced
            sigma = reduce(np.kron,[rho]*n)
            w = (2/9)**(n//2)
            p = balanced.sum()*w
            for sign in (-1,1):
                effect = (eye+sign*g)/2
                code = (np.diag(balanced.astype(float))+sign*g)/2
                joint = code+(eye-np.diag(balanced.astype(float)))/sqrt(2)
                close(joint@joint,effect)
                omega = sigma+sign*w*g
                close(2*joint@sigma@joint,omega)
                close(2*np.sqrt(sigma)@effect@np.sqrt(sigma),omega)
                close(np.trace(code@omega),p)
                z = np.linalg.eigvalsh(omega)
                z = z[z>1e-12]
                close(z@np.log(z)-np.diag(omega)@np.log(np.diag(sigma)),p*np.log(2))
                # Verify the local realization with a discrete clock average.
                result = np.zeros(eye.shape,complex)
                for step in range(n+1):
                    u = np.diag([1,np.exp(-2j*np.pi*step/(n+1))])
                    xt = u@x@u.conj().T
                    maps = {}
                    for e in (-1,1):
                        projection = (np.eye(2)+e*xt)/2
                        k = sqrt(2)*np.sqrt(rho)@projection
                        close(k.conj().T@k,projection)
                        maps[e] = k@rho@k.conj().T
                    close(maps[1]+maps[-1],rho)
                    for flags in product((-1,1),repeat=n):
                        if np.prod(flags)==sign:
                            result += 2*reduce(np.kron,[maps[e] for e in flags])/(n+1)
                close(result,omega)

    def test_cost_of_effect(self):
        for m in range(1,5):
            n = 2*m
            identity = np.eye(2**n)
            g = identity[::-1]*np.array([i.bit_count()==m for i in range(2**n)])
            effect = (identity+g)/2
            block = effect.reshape([2**m]*4).transpose(0,2,1,3).reshape(4**m,4**m)
            self.assertEqual(np.linalg.matrix_rank(block),m+2)
            # Check exact interpolation for powers up to 3 by testing
            # coefficients against all possible total degrees.
            for power in (1,2,3):
                degree = m*power
                for exponent in range(degree+1):
                    value = sum((-1)**(i+1)*comb(degree+1,i)*i**exponent
                                for i in range(1,degree+2))
                    self.assertEqual(value,int(exponent==0))

    def test_tables(self):
        with Path(__file__).with_name("affine.csv").open(newline="") as f:
            self.assertEqual(list(csv.reader(f)),[list(map(str,row)) for row in rec.affine_rows()])
        self.assertEqual(rec.affine(32).plus,10187)
        self.assertEqual(rec.affine(64).minus,3550924525113)
        for m in range(2,101):
            self.assertGreaterEqual(comb(2*m,m),4**m/sqrt(4*m))
        for n in (4,6,8):
            _,bias,dist = rec.phase_test(n,Fraction(1,3))
            self.assertEqual(bias,Fraction(1,3**n))
            self.assertEqual(bias+2*dist,1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
