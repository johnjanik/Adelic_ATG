"""Worst-case disturbance with a reference. Exact channel mixtures and direct tests."""
from fractions import Fraction as F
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
