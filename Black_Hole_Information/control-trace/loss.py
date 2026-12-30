"""Worst-case disturbance with a reference. Exact channel mixtures and direct tests."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
import numpy as np
import sympy as sp
from encoder import labels,words,partners,write


def channels():
    B=sp.Matrix([[int(j in partners(A)) for j in range(1,6)] for A in words])
    W=sp.Matrix([[int(partners(A)==S) for S in labels] for A in words])
    J=sp.ones(20)
    G=(J+B*B.T)/4
    H=W*W.T
    rows=[]
    for k in range(11):
        eta=sp.Rational(k,10)
        silent=eta*J+(1-eta)*H
        ignored=silent.multiply_elementwise(G)
        values=[]
        for A,c in [(silent,(1+9*eta)/10),(ignored,(1+6*eta)/10)]:
            assert A.diagonal()==sp.ones(1,20)
            assert A*J==20*c*J
            residual=A-c*J
            assert residual*J==sp.zeros(20)
            assert all(v>=0 for v in residual.eigenvals())
            error=sum(m*abs(e) for e,m in (J-A).eigenvals().items())/40
            assert error==1-c
            values.append(float(error))
        rows.append([float(eta),*values])
    write('residual','memory_overlap silent_error ignored_error',rows)
    assert sp.trace(B.T*B)==60 and (G-sp.Rational(7,10)*J).rank()==4
    print('22 exact mixtures and Choi witnesses checked. The minimum discarded error is 3/10.')
    return np.array(G,dtype=float)


def phases():
    # Each list either keeps the hit sign or reverses all three hit signs.
    # Entanglement fidelity relative to the identity for the ignored outcome.
    B=np.array([[int(j in S) for j in range(1,6)] for S in labels])
    counts=Counter()
    for signs in product((-1,1),repeat=10):
        t=np.array(signs)@B
        counts[F(1,4)+F(int(t@t),400)]+=1
    assert counts[F(7,10)]==2 and counts[F(1,4)]==12
    assert sorted(counts)[-2]==F(11,20)
    rows=[[v,counts[v],1-v] for v in sorted(counts)]
    write('phases','fidelity sign_assignments error_lower_bound',rows)
    # Mark a plus if the complement of the hit list is an edge of the five-cycle.
    def sign(S):
        i,j=sorted(set(range(1,6))-set(S))
        return 1 if j-i in (1,4) else -1
    for signs in ([sign(partners(A)) for A in words],
                  [1 if 0 in A else -1 for A in words]):
        D=sp.Matrix([[signs[i]*int(j in partners(A)) for j in range(1,6)]
                     for i,A in enumerate(words)])
        assert sp.ones(1,20)*D==sp.zeros(1,5)
        G=(sp.ones(20)+D*D.T)/4
        assert sum(m*abs(e) for e,m in
                   (G-sp.ones(20)).eigenvals().items())/40==F(3,4)
    print('1024 list sign patterns checked. Both the cycle and pivot twists give error 3/4.')


def tests(G):
    rng=np.random.default_rng(53)
    rows=[]
    for n in range(1,13):
        p=F(7,10)**n
        # Trace of each product Kraus amplitude factors by copy.
        assert (F(1,2)**2+5*F(3,10)**2)**n==p
        rows.append([n,str(p),float(1-p)])
    write('replicas','copies entanglement_fidelity worst_case_error',rows)
    for j in range(300):
        p=rng.dirichlet(np.full(20,.5))
        # |A> times its normalized reference vector is orthogonal for distinct A.
        delta=(G-1)*np.sqrt(np.outer(p,p))
        assert np.sum(abs(np.linalg.eigvalsh(delta)))/2 <= .3+1.e-13
    T=np.kron(G,G)
    assert abs(np.sum(abs(np.linalg.eigvalsh(T-1)))/800-.51)<1.e-12
    print('300 random reference tests and the 400-word two-copy optimum verified.')


if __name__=='__main__':
    tests(channels())
    phases()
