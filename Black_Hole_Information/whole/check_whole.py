"""Independent small cases for BHI-04. Run with OPENBLAS_NUM_THREADS=1."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, log2, pi
from pathlib import Path
import csv
import unittest

import numpy as np
import whole as w

I = np.eye(2)
X = np.array([[0.,1.],[1.,0.]])
Y = np.array([[0.,-1j],[1j,0.]])
Z = np.diag([1.,-1.])
rho = np.diag([2/3,1/3])


def kron(*mats):
    a = np.array([[1.]])
    for b in mats:
        a = np.kron(a,b)
    return a


def at(mat,pos,n):
    return kron(*(mat if j==pos else I for j in range(n)))


def sector(bits,B):
    """Single tree, with the metadata of p. 3. None denotes a mixed node."""
    row = list(bits)
    out = []
    while len(row)>1:
        nxt = []
        for j in range(0,len(row),B):
            children = row[j:j+B]
            mixed = children.count(None)
            pure = set(children)-{None}
            if mixed==0 and len(pure)==1:
                entry,value = "pure",children[0]
            else:
                entry,value = ("terminal" if mixed==0 else
                    ("branch" if mixed>1 else
                     ("productive" if len(pure)>1 else "uniform"+str(next(iter(pure))))),None)
            out.append(entry)
            nxt.append(value)
        row=nxt
    return (sum(bits),tuple(out))


def swap(A,B):
    return (np.eye(A[0].shape[0])+sum(a@b for a,b in zip(A,B)))/2


def rotate(v,t):
    return np.eye(v.shape[0])*np.cos(t)+1j*v*np.sin(t)


def move(angles):
    n=len(angles)+1
    pauli=[[at(a,i,n) for a in (X,Y,Z)] for i in range(n)]
    direct=pauli[0]
    u=np.eye(2**n)
    for i,t in enumerate(angles,1):
        v=rotate(swap(direct,pauli[i]),t)
        direct=[v@a@v.conj().T for a in direct]
        u=u@rotate(swap(pauli[0],pauli[i]),t)
    return direct,[u@a@u.conj().T for a in pauli[0]]


def sign_ops(n,s):
    m=n//2
    S=np.diag([float(i.bit_count()==m) for i in range(2**n)])
    G=S[::-1,:]
    P=(S+s*G)/2
    D=np.eye(2**n)-S
    return S,G,P,D


def cut(M,n):
    h=2**(n//2)
    return M.reshape(h,h,h,h).transpose(0,2,1,3).reshape(h*h,h*h)


def rank(M):
    return np.linalg.matrix_rank(M,tol=1e-8)


class Checks(unittest.TestCase):
    def test_sector_degrees(self):
        for B,n in [(2,8),(3,9),(4,16)]:
            states=[sector([(x>>j)&1 for j in range(n)],B) for x in range(1<<n)]
            # The tree is transitive on leaves. Also check every site on small trees.
            for i in range(n if n<16 else 1):
                near=defaultdict(set)
                for x,s in enumerate(states):
                    t=states[x^(1<<i)]
                    near[s].add(t)
                    self.assertLessEqual(abs(s[1].count("terminal")-t[1].count("terminal")),2)
                self.assertLessEqual(max(map(len,near.values())),8)

    def test_long_chain(self):
        for B,depth in [(2,12),(4,6),(8,4)]:
            n=B**depth
            a=sector([0]*n,B)
            b=sector([1]+[0]*(n-1),B)
            self.assertEqual(a[1].count("terminal"),0)
            self.assertEqual(b[1].count("terminal"),1)
            self.assertEqual(b[1].count("uniform0"),depth-1)

    def test_regular_polynomial(self):
        # Compare integer convolution with the factorization modulo two.
        for B in (4,8,16):
            for K in range(1,7):
                coeff=[comb(K,t) for t in range(K+1)]
                for p in range(K+1):
                    other=[0]*len(coeff)
                    for i in range(p+1):
                        for j in range(K-p+1):
                            other[p+i*(B-2)+j] += comb(p,i)*comb(K-p,j)
                    self.assertEqual([x%2 for x in coeff],[x%2 for x in other])
                    coeff=np.convolve(np.array(coeff,dtype=object),
                                      [0]+[comb(B-1,j) for j in range(1,B-1)]+[0]).tolist()

    def test_regular_digits(self):
        for L in range(2,12):
            h,K=5*L,2*L+1
            B=1<<(32*K-1).bit_length()
            n=K-1+K*sum(B**i for i in range(1,h+1))
            for M in (n//2-1,n//2,n//2+1):
                digits={(M//B**i)%B for i in range(1,h)}
                self.assertEqual(digits,{B//2+L})
            for p in range(L):
                bad={(u+p+(B-2)*v)%B for u in range(K-p+1) for v in range(p+1)}
                for change in range(1-L,L):
                    self.assertNotIn(B//2+L+change,bad)
            self.assertEqual((n//2).bit_count(),h*K.bit_count()+(K-1).bit_count())

    def test_hierarchy_margins(self):
        for i in range(1,30):
            p=w.parameters(2**i)
            self.assertTrue(p['margin_ok'])
            self.assertGreaterEqual(p['valuation'],2**i)
            self.assertLess(p['error_upper'],Fraction(50000,2**i))
        self.assertLess(w.parameters(65536)['error_upper'],Fraction(751,1000))

    def test_handoff(self):
        a=[.19,pi/2,.45,.27]
        b=[.01,pi/2,.43,.32]
        P,Q=move(a)
        R,_=move(b)
        f=kron(*[X]*(len(a)+1))
        for i,(p,q,r) in enumerate(zip(P,Q,R)):
            np.testing.assert_allclose(p,q,atol=2e-14)
            np.testing.assert_allclose(f@p@f,(-1 if i else 1)*p,atol=2e-14)
            self.assertLessEqual(np.linalg.norm(p-r,2),2*(.02+.05)+1e-12)
            for j in (0,1):
                for m in (X,Z):
                    v=at(m,j,len(a)+1)
                    np.testing.assert_allclose(v@p,p@v,atol=2e-14)

    def test_clifford_average(self):
        # A cyclic tournament on 5 vertices. Verify signs symbolically on 10 edges.
        edges=[(u,v) for u in range(5) for v in range(5) if (v-u)%5 in (1,2)]
        for i in range(5):
            self.assertEqual(sum(v==i for u,v in edges)%2,0)
            for j in range(i):
                self.assertEqual(sum({u,v}=={i,j} for u,v in edges),1)
        gam=[kron(*([Z]*j+[m]+[I]*(3-j))) for j in range(4) for m in (X,Y)]
        H=[(gam[j]+gam[j+1])/np.sqrt(2) for j in range(0,8,2)]
        rng=np.random.default_rng(422)
        D=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
        old=D.copy()
        bounds=[]
        for i,u in enumerate(H):
            for j,v in enumerate(H):
                np.testing.assert_allclose(u@v+v@u,2*(i==j)*np.eye(16),atol=1e-13)
            bounds.append(np.linalg.norm(u@old-old@u,2))
            D=(D+u@D@u)/2
        for u in H:
            np.testing.assert_allclose(u@D,D@u,atol=1e-13)
        self.assertLessEqual(np.linalg.norm(D-old,2),sum(bounds)/2)

    def test_clean_exchange(self):
        for n in (2,4,6,8):
            for x in product((0,1),repeat=n):
                for depth in range(n.bit_length()-1):
                    row=w.blocks(list(x),depth)
                    for outer,borrowed in product((0,1),repeat=2):
                        obj=w.Carrier(x)
                        obj.controls[:]=outer,borrowed
                        obj.exchange(depth,0,1,0)
                        target=list(x)
                        if outer and len(row)>=2:
                            for i,j in zip(*row[:2]):
                                target[i],target[j]=target[j],target[i]
                        self.assertEqual((obj.x,obj.controls,obj.charge),
                                         (target,[outer,borrowed],0))

    def test_all_words(self):
        for n in (2,4,6,8):
            visits=set()
            for x in product((0,1),repeat=n):
                c=w.Carrier(x)
                self.assertEqual(c.run(-1),(tuple(1-z for z in x),-1)
                                  if sum(x)*2==n else (x,1))
                visits.add(c.visits)
            self.assertEqual(len(visits),1)
        for x in ("000011110011","110000110011","000000111111","0000111100001111"):
            self.assertEqual(w.Carrier(map(int,x)).run(),(tuple(1-int(z) for z in x),1))

    def test_route(self):
        for n in range(2,82,2):
            self.assertEqual(w.transport(n,1),(n//2,n*n//2))
            for cap in (2,3,4):
                self.assertGreaterEqual(w.transport(n,cap)[1]*cap,n*n//2)

    def test_instruments(self):
        for n in (2,4,6,8):
            ident=np.eye(2**n)
            sig=kron(*[rho]*n)
            total=np.zeros_like(sig)
            for s in (-1,1):
                S,G,P,D=sign_ops(n,s)
                Q=P+D/np.sqrt(2)
                M=(ident+s*G)/2
                np.testing.assert_allclose(Q@Q,M,atol=1e-14)
                expected=(sig+s*(2/9)**(n//2)*G)/2
                np.testing.assert_allclose(Q@sig@Q,expected,atol=1e-14)
                ks=[P,D/2,D/2]
                np.testing.assert_allclose(sum(a@a for a in ks),M,atol=1e-14)
                np.testing.assert_allclose(sum(a@sig@a for a in ks),expected,atol=1e-14)
                total+=sum(a@a.T for a in ks)
                self.assertEqual(rank(cut(M,n)),n//2+2)
                for A in (Q,P):
                    # Full doubled cut for small sizes. The general cut is a Kronecker product.
                    self.assertEqual(rank(cut(A,n))**2,w.costs(n)[2])
                    if n<=4:
                        self.assertEqual(rank(kron(cut(A,n),cut(A,n))),w.costs(n)[2])
            np.testing.assert_allclose(total,ident,atol=1e-14)

    def test_common_root_list(self):
        for n in (2,4,6,8):
            S,G,_,_=sign_ops(n,1)
            m=n//2
            for base,target in [(I,S),(X,G)]:
                mat=np.zeros_like(S,dtype=complex)
                for j in range(m+1):
                    z=np.exp(2j*pi*j/(m+1))
                    mat+=z**(-m)*kron(*[base@np.diag([1,z])]*n)/(m+1)
                np.testing.assert_allclose(mat,target,atol=1e-13)

    def test_transfer_gap(self):
        for n in range(2,100,2):
            e,l,u=w.costs(n)
            self.assertTrue(e<l<=u)
        for n in (2,4,6):
            m=n//2
            _,_,P,D=sign_ops(n,1)
            Q=P+D/np.sqrt(2)
            transitions=set()
            for y,x in zip(*np.nonzero(Q)):
                self.assertEqual(int(x).bit_count(),int(y).bit_count())
                transitions.add(int(y>>m).bit_count()-int(x>>m).bit_count())
            self.assertEqual({a-b for a in transitions for b in transitions}
                             & set(range(-m,m+1,2)),set(range(-m,m+1,2)))
            self.assertGreaterEqual(len(transitions),3)
            if n==2:
                # Exact rank decomposition by charge transfers, including the diagonal.
                split=kron(cut(Q,n),cut(Q,n))
                labels=[(i-j,k-l) for i,j,k,l in product((0,1),repeat=4)]
                for i,j in zip(*np.nonzero(split)):
                    self.assertEqual(labels[i],tuple(-x for x in labels[j]))

    def test_invisible_effects(self):
        # Compute the simultaneous kernel in the complete permutation-invariant
        # Pauli orbit basis. Include common-time invariance by commuting with weight.
        for n in (2,3,4,5):
            orbit=defaultdict(lambda:np.zeros((2**n,2**n),dtype=complex))
            for letters in product(range(4),repeat=n):
                orbit[tuple(sorted(letters))]+=kron(*[(I,X,Y,Z)[i] for i in letters])
            N=np.diag([i.bit_count() for i in range(2**n)])
            columns=[]
            for A in orbit.values():
                constraints=[(N@A-A@N).ravel()]
                m=2**(n-1)
                for a in (I/2,rho):
                    t=a[0,0]*A[:m,:m]+a[1,1]*A[m:,m:]
                    constraints.append((t-np.eye(m)*np.trace(t)/m).ravel())
                columns.append(np.concatenate(constraints))
            self.assertEqual(len(columns)-rank(np.column_stack(columns)),1+int(n%2==0))

    def test_residue_instrument(self):
        e,f=np.array([1,0,0,0]),np.array([-1.,1.,1.,1.])/2
        for n in (6,8,10):
            m=n//2
            u,v,kept,traced=w.residues(n)
            S,G,P,D=sign_ops(n,1)
            sig=np.diag([float(Fraction(2,3)**(n-i.bit_count())*
                               Fraction(1,3)**i.bit_count()) for i in range(2**n)])
            eff=P+D/2
            R=[np.array([(i.bit_count()-m)%t!=0 for i in range(2**n)],dtype=float)
               for t in (u,v)]
            A=[(x*R[0]+y*R[1])/2 for x,y in zip(e,f)]
            squared=sum(a*a for a in A)
            np.testing.assert_allclose(eff@eff+np.diag(squared),eff)
            np.testing.assert_allclose(eff@sig@eff+np.diag(squared)@sig,sig@eff)
            self.assertEqual(kept,rank(cut(eff+np.diag(A[0]+2*A[1]),n))**2)
            self.assertTrue(traced < kept <= w.costs(n)[2])
            # Compress each half exactly to one copy of each diagonal and
            # each complemented weight. These are independent coordinates.
            inds=np.array([2**i-1 for i in range(m+1)])
            h=2**m
            sel=np.r_[inds*(h+1),inds*h+(h-1-inds)]
            compressed=[cut(z,n)[np.ix_(sel,sel)] for z in [eff]+[np.diag(a) for a in A]]
            self.assertEqual(rank(sum(kron(z,z) for z in compressed)),traced)

    def test_table(self):
        with Path(__file__).with_name("costs.csv").open() as f:
            self.assertEqual(list(csv.reader(f)),[[str(x) for x in row] for row in w.table()])
        for n in range(2,258,2):
            p,a,b=w.parity(n,Fraction(1,3))
            self.assertEqual((a,b),(Fraction(2,3),Fraction(1,3)))
            self.assertLessEqual(p,Fraction(8,9)**(n//2))


if __name__=="__main__":
    unittest.main(verbosity=2)
