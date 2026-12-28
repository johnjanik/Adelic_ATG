"""BHI-05. Independent finite checks. Requires NumPy and Python >=3.10."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, sqrt, pi
from pathlib import Path
import unittest
import numpy as np

import selection as s

I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])


def close(a,b,tol=1e-9):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)


def kron(*args):
    r=np.ones((1,1))
    for arg in args:
        r=np.kron(r,arg)
    return r


def rank(A):
    return np.linalg.matrix_rank(A,tol=1e-8)


def singlet_counts(m):
    """Simulate projection onto t singlets by independent weight generating functions."""
    p=1<<(m.bit_length()-1)
    polys=[1]
    for _ in range(m-p):
        polys=[0]+polys
    for _ in range(2*p):
        polys=[x+y for x,y in zip(polys+[0],[0]+polys)]
    return polys[m]//2


def full_shell(n):
    return np.diag([int(x.bit_count()*2==n) for x in range(2**n)])


class Checks(unittest.TestCase):
    def test_binary_obstruction(self):
        for m in range(1,100):
            self.assertEqual(singlet_counts(m)%2,1)
            lo=s.lower(2*m)
            if lo is None:
                self.assertEqual(comb(2*m,m)//2%2,1)
            else:
                self.assertGreater(2*m*lo*lo,4)
        # A concrete odd compression, with generic Pauli direction.
        rng=np.random.default_rng(114)
        v=rng.normal(size=(6,3))+1j*rng.normal(size=(6,3))
        W=np.linalg.qr(v)[0]
        def poly(theta):
            u=kron(np.sin(theta)*X+np.cos(theta)*Z,np.eye(3))
            return np.linalg.det(W.conj().T@u@W).real
        a,b=0.,pi
        for _ in range(52):
            mid=(a+b)/2
            if poly(a)*poly(mid)>0:a=mid
            else:b=mid
        self.assertLess(abs(poly(a)),1e-12)

    def test_length(self):
        for q,b in product([1,2,8,128,2**20,2**25],[2,4,6,128,10**14]):
            p=s.length(q,b)
            self.assertTrue(p['ok'])
            r,a,L=p['r'],p['a'],p['L']
            self.assertTrue(a//2<q*r*sqrt(b)<=a)
            self.assertEqual(a.bit_count(),1)
            self.assertGreaterEqual(p['B'],32*(2*L+1))
            err=64*(24*16/sqrt(b)+2*q*sqrt(2)*r*16*pi*16/a)
            self.assertLess(err,p['error_bound'])
        self.assertAlmostEqual(s.length(2**20,2**40)['double_log'],78.863416,places=5)

    def test_thinning(self):
        rng=np.random.default_rng(23)
        for j in range(10):
            order=rng.permutation(601+j)
            old=list(range(len(order)))
            for a in (2,4,8,16,32,64):
                self.assertLessEqual(max(sum(i!=k and abs(i-k)<=a for i in old)
                                         for k in old),4)
                take=[]
                for k in sorted(old,key=lambda i:order[i]):
                    if all(abs(k-i)>a for i in take):take.append(k)
                self.assertTrue(all(abs(i-k)>a for i,k in combinations(take,2)))
                self.assertTrue(all(min(abs(k-i) for i in take)<=2*a for k in range(len(order))))
                old=take

    def test_matching_changes(self):
        # Complete graph on four vertices. Only a disjoint matching moves.
        edges=list(combinations(range(4),2))
        d=0.17
        def gamma(i,t):
            mats=[]
            for e in edges:
                x,y=X,Z
                if e in [(0,1),(2,3)]:
                    x,y=np.cos(t)*X+np.sin(t)*Z,np.cos(t)*Z-np.sin(t)*X
                mats.append(x if i==e[0] else y if i==e[1] else I)
            return kron(*mats)
        ds=[gamma(i,d)-gamma(i,0) for i in range(4)]
        for a,b in product(ds[:2],ds[2:]):
            close(a@b+b@a,0)
        self.assertLessEqual(np.linalg.norm(sum(ds)/2,2),sqrt(2)*d)
        for r in (5,9,13):
            for t in range(r):
                pts=[i for e in combinations(range(r),2) if sum(e)%r==t for i in e]
                self.assertEqual(len(set(pts)),r-1)
                self.assertEqual(len(pts),r-1)

    def test_survivor_average(self):
        # A small test for the twirling inequality on the entire balanced shell.
        S=full_shell(4)
        g=np.random.default_rng(222)
        A=g.normal(size=S.shape)+1j*g.normal(size=S.shape)
        A*=np.equal.outer([i.bit_count() for i in range(16)],
                          [i.bit_count() for i in range(16)])
        A/=np.linalg.norm(A,2)
        pauli=[kron(a,b,I,I) for a,b in product((I,X,Y,Z),repeat=2)]
        avg=sum(u@A@u.conj().T for u in pauli)/16
        close(avg,kron(np.eye(4),np.trace(A.reshape(4,4,4,4),axis1=0,axis2=2)/4))
        for u in pauli:close(u@avg,avg@u)
        self.assertLessEqual(np.linalg.norm((avg-A)@S,2),
                             max(np.linalg.norm((A@u-u@A)@S,2) for u in pauli))

    def test_reflection(self):
        for n in range(2,11):
            for x in product((0,1),repeat=n):
                y=s.reflection(x,n)
                self.assertEqual(s.reflection(y,n),x)
                self.assertEqual(sum(x)+sum(y),n)
                y=s.reflection(y[:-1]+(1-y[-1],),n-1)
                self.assertEqual(s.prefix_step(x,n)[0],y)
                for i in range(n-1):
                    a=list(x)
                    a[i],a[n-1]=a[n-1],a[i]
                    self.assertEqual(s.predicate(a,i,n),s.predicate(x,i,n))

    def test_all_balanced(self):
        total=0
        for n in range(2,15,2):
            for bits in combinations(range(n),n//2):
                x=tuple(int(i in bits) for i in range(n))
                out,phase,states,visits=s.route(x,-1)
                self.assertEqual(out,tuple(1-i for i in x))
                self.assertTrue(all(sum(y)==n//2 and len(e)<=1 for _,y,e in states))
                self.assertEqual((phase,visits),(-1,3*comb(n,2)))
                total+=1
        self.assertEqual(total,4706)
        self.assertEqual(s.route((1,1,1,0),-1)[:2],((1,1,1,0),1))
        x=(1,1,0,0)
        a=s.prefix_step(x,4)[0]
        self.assertTrue(s.predicate(x,2,4))
        self.assertFalse(s.predicate(a,2,4))

    def test_phase_test(self):
        for m in range(2,15):
            z=np.exp(2j*pi*np.arange(m)/m)
            def read(t):
                return abs(np.array([sum((v*t)**np.arange(m))/m for v in z.conj()]))**2
            close([read(t) for t in z],np.eye(m))
            for t in np.exp(2j*pi*np.arange(35)/35):
                close(sum(read(t)),1)
        # Explicit spectral factor g for f=(2+z+1/z)/4. Peel z^2 U in order.
        a,b=(1/sqrt(2)+.5)/2,(1/sqrt(2)-.5)/2
        poly=np.zeros((5,2,2),dtype=complex)
        poly[1:4,0,0]=poly[1:4,1,1]=[.25,.5,.25]
        poly[2:,1,0]=[a,b-a,-b]
        poly[:3,0,1]=[b,a-b,-a]
        def value(t,P):
            return sum(v*t**j for j,v in enumerate(P))
        orig=poly.copy()
        factors=[]
        for _ in range(4):
            lead=poly[-1]
            P=lead@np.linalg.pinv(lead,rcond=1e-8) if np.linalg.norm(lead)>1e-9 else 0*lead
            close(P@poly[0],0)
            factors.append(P)
            poly=(I-P)@poly[:-1]+P@poly[1:]
        for z in np.exp(2j*pi*np.arange(50)/50):
            A=value(z,orig)
            close(A@A.conj().T,I)
            V=poly[0]
            for P in reversed(factors):V=(I-P+z*P)@V
            close(A,V)

    def test_temporal_inequality(self):
        for n in (2,4,6,8,10):
            for u in product(range(3),repeat=n):
                x=sorted(u)
                best=sum(x[n//2:])-sum(x[:n//2])
                self.assertGreaterEqual(best,n-u.count(1)-abs(sum(u)-n))
        for c in range(1,18):
            self.assertGreater(s.route_bound(c,72*c*c),2)
        self.assertGreater(s.route_bound(1,72),2.026)

    def test_transfer_count(self):
        for n in range(6,70,2):
            m=n//2
            rb=s.ranks(n)
            self.assertGreater(rb["general"],rb["effect"])
            self.assertLess(rb["general"],rb["old_traced"])
            pairs={(j,l) for j in range(m+1) for l in range(m+1)}
            self.assertEqual(len({(l-j,l-m+j) for j,l in pairs}),len(pairs))
        for m in (2,3,4):
            # Minimal output choices per noncentral left weight.
            for left in product(range(m+1),repeat=m+1):
                blocks={(0,0)}
                for j,l in enumerate(left):
                    for y in (l,m-l):
                        blocks.update([(y-j,y-m+j),(y-j,y-j)])
                self.assertGreaterEqual(len(blocks),2*m+(5 if m%2 else 1))

    def test_opposite_residues(self):
        for el in (3,5,7,9,17):
            a=np.zeros((el,(el-1)//2))
            for j in range(1,(el+1)//2):
                a[j,j-1],a[-j,j-1]=1,-1
            C=a@a.T
            close(C,np.eye(el)-np.eye(el)[(-np.arange(el))%el])
            H=np.fft.ifft(np.fft.fft(C+1,axis=0),axis=1)
            self.assertEqual((abs(H)>1.e-8).sum(),2*el-1)
            # Actual compressed cut using one representative for each half weight.
            S=np.add.outer(np.arange(el),np.arange(el))
            F0=(S==el-1).astype(float)
            B=np.block([[np.ones_like(S),np.zeros_like(S)],[np.zeros_like(S),F0]])
            mats=[np.pad(v[(S-el+1)%el],((0,el),(0,el))) for v in a.T]
            cut=kron(B,B)+sum(kron(z,z) for z in mats)
            self.assertEqual(rank(cut),el**2+4*el-1)

    def test_rational_residues(self):
        K=s.kernel20()
        for i in range(20):
            self.assertEqual(K[i][i],int(i!=0))
        rows=[r[1:] for r in list(s.kraus_table())[1:]]
        self.assertEqual(len(rows),18)
        for i,j in product(range(20),repeat=2):
            self.assertEqual(sum(4*r[i]*r[j] for r in rows),K[i][j])
        S=np.array(K,dtype=float)
        self.assertEqual(rank(S),6)
        H=np.fft.ifft(np.fft.fft(1+S,axis=0),axis=1)
        self.assertEqual(set(zip(*np.where(abs(H)>1e-9))),set(product(s.MODES,repeat=2)))
        for k in range(20):
            close(float(s.average_power(k)),sum(np.exp(2j*pi*k*u/20)
                  for u in range(20) if gcd(u,20)==1)/8)
        # Check rank after retaining, with a generic real register contraction.
        A=np.array(rows,dtype=float)
        left=np.add.outer(np.arange(17),np.arange(17))
        diag=1+(np.arange(1,19)@A)[(left-16)%20]
        self.assertEqual((rank(diag)+rank((left==16)*1.0))**2,576)
        self.assertEqual(17**2+34+np.count_nonzero(abs(H)>1e-9),372)

    def test_modes_minimum(self):
        self.assertEqual(Counter(row[-1] for row in s.eighteen()),{10:3,14:18,16:6,6:1})
        # Search every symmetric set of up to 6 modes including 0.
        for P in range(17,34):
            for size in range(6):
                for a in combinations(range(1,P//2+1),size):
                    U={0}|set(a)|{P-i for i in a}
                    if len(U)<=6:
                        self.assertLess(len({(x-y)%P for x,y in product(U,repeat=2)}),P)
        self.assertGreater(min(s.difference_counts()),0)
        for u in (1,3,7,9,11,13,17,19):
            self.assertEqual({u*i%20 for i in s.MODES},set(s.MODES))

    def test_equivalence(self):
        C=np.array([[3,1],[1,3]])/4
        inverse=np.array([[3,-1],[-1,3]])/2
        for k in range(1,6):
            close(kron(*[C]*k)@kron(*[inverse]*k),np.eye(2**k))
        for n in (4,6):
            S=full_shell(n)
            G=kron(*[X]*n)@S
            same=np.eye(2**n)
            for a in [I/2,np.diag([2/3,1/3])]:
                prior=kron(*[a]*n)
                for c in [0,.5,1]:
                    posterior=prior@(same+c*G)
                    for j in range(n):
                        close(np.trace((posterior-prior).reshape((2,)*(2*n)),
                                       axis1=j,axis2=n+j),0)
                    if c==1:
                        self.assertEqual(rank(posterior@S),comb(n,n//2)//2)
                    else:
                        self.assertEqual(rank(posterior@S),comb(n,n//2))

    def test_cube(self):
        words=list(product(range(2),repeat=4))
        graph=[(x,x^(1<<i)) for x in range(16) for i in range(4) if not x&(1<<i)]
        valid=[b for b in product((0,1),repeat=len(words))
               if all(b[i]!=b[j] for i,j in graph)]
        self.assertEqual(len(valid),2)
        self.assertIn(tuple(sum(x)%2 for x in words),valid)
        # A local reflection with a polar angle different from pi/2 leaks.
        S=full_shell(4)
        for t in (0.,.23,.78,pi/2):
            B=np.sin(t)*X+np.cos(t)*Z
            H=kron(B,X,Y,X)
            P=(S+S@H@S)/2
            self.assertEqual(bool(np.linalg.norm(P@P-P)<1e-8),t==pi/2)
            if t==pi/2:
                for i in range(4):
                    close(P@kron(*([I]*i+[Z]+[I]*(3-i)))@P,0)

    def test_flags(self):
        for n,c in product(range(1,7),[F(0),F(1,4),F(1,2),F(-1,2),F(1)]):
            p=(1+c)/2
            prob=[p**(n-i)*(1-p)**i for i in range(n+1)]
            acc=sum(max(prob[(x^y).bit_count()] for x in range(2**n)) for y in range(2**n))
            self.assertEqual(acc/(2**n),s.flag_success(c,n))

    def test_fidelity(self):
        # Unequal priors and nonidentical phases. Form actual recovery isometries
        # after each known site loss and contract against a purification.
        rng=np.random.default_rng(998)
        n=4
        words=np.array([x for x in product((0,1),repeat=n) if 2*sum(x)==n])
        d=len(words)
        for bias in [0,.2,-.7,.95]:
            for k in range(6):
                bases=np.exp(1j*rng.normal(size=(8,n))@(2*words-1).T)
                if k==0:u=(1-abs(bias))*bases[0]
                else:u=(1-abs(bias))*rng.dirichlet(np.ones(8))@bases
                C=np.diag(u)[:,::-1]
                close(C,C.conj().T)
                avg=0
                for sign in (1,-1):
                    p=(1+sign*bias)/2
                    tau=(np.eye(d)+sign*C/(2*p))/d
                    E,V=np.linalg.eigh(tau)
                    self.assertGreaterEqual(min(E),-1e-10)
                    root=(V*np.sqrt(E.clip(min=0)))@V.conj().T
                    psi=root.reshape(-1)
                    fe=.5*np.mean(np.sqrt(1+(abs(u)/(2*p))**2))**2
                    avg+=p*fe
                    for site in range(n):
                        actual=0
                        for z in (0,1):
                            Q=np.diag((words[:,site]==z).astype(int))
                            L,sv,R=np.linalg.svd(Q@tau)
                            op=R.conj().T@L.conj().T@Q
                            close(op.conj().T@op,Q)
                            amp=np.vdot(psi,kron(op,np.eye(d))@psi)
                            close(abs(amp),sum(sv))
                            actual+=abs(amp)**2
                        close(fe,actual)
                eta=1-avg
                self.assertLessEqual(abs(bias),eta/(1-eta)+1e-8)
                # Minimum over the finite sampled bases bounds e from above.
                tested=(1-max(abs(np.real(bases.conj()@u)))/d)/2
                self.assertLessEqual(tested,eta+1e-8)
                # The triangle inequality gives a lower bound on e.
                lo=(1-np.mean(abs(u)))/2
                self.assertLessEqual(eta,2*lo*(1-lo)+1e-8)
        for a in map(F,range(101)):
            e=1-s.flag_success(a/100,1)
            self.assertEqual(1-s.fidelity(a/100),2*e*(1-e))

    def test_nonlocal_sign(self):
        # Equal-amplitude complement coherences give a sharp invisible effect.
        words=[''.join(map(str,x)) for x in combinations(range(1,7),3)]
        u={x:(-1 if x in ('123','456') else 1) for x in words}
        self.assertNotEqual(u['123']/u['124'],u['135']/u['145'])
        C=np.diag(list(u.values()))[:,::-1]
        P=(np.eye(20)+C)/2
        close(P@P,P)
        self.assertEqual(rank(P),10)
        for i in '123456':
            Zsite=np.diag([1 if i in x else -1 for x in words])
            close(P@Zsite@P,0)
            close(Zsite@C@Zsite,-C)

    def test_files(self):
        for fname,fn in [('bounds.csv',s.table),('kraus.csv',s.kraus_table)]:
            with Path(__file__).with_name(fname).open() as f:
                self.assertEqual(list(csv.reader(f)),[list(map(str,row)) for row in fn()])


if __name__=='__main__':
    unittest.main(verbosity=2)
