"""Reconstruct the common pointer density from overlapping projective ready orbits."""
import numpy as np
import sympy as sp
from program import power
from encoder import labels, write


def constraints():
    # Normalize the initial uncompressed matrix by its positive ready entry.
    # For all S, its one-circle orbit fixes the hit entries of column zero.
    # Unknown 5-by-5 Hermitian corrections must have zero sum on each list row.
    M=sp.zeros(5)
    for i in range(5):
        M[i,i]=sp.Symbol('d%d'%i,real=True)
        for j in range(i):
            a,b=sp.symbols('a%d%d b%d%d'%(i,j,i,j),real=True)
            M[i,j]=a+sp.I*b
            M[j,i]=a-sp.I*b
    var=sorted(M.free_symbols,key=str)
    def matrix(expr):
        L=[part for e in expr for part in e.as_real_imag()]
        return sp.linear_eq_to_matrix(L,var)[0]
    def equations(S):
        return [sum(M[j-1,k-1] for k in S) for j in S]
    eq=[e for S in labels for e in equations(S)]
    push=matrix(eq)
    assert len(var)==25 and push.rank()==24
    assert matrix(eq+[M[0,0]]).rank()==25
    d=M.subs(dict(zip(var,push.nullspace()[0])))
    assert d==d[1,0]*(sp.ones(5)-3*sp.eye(5))
    print('The ten lists leave one real Hermitian direction. One diagonal ratio removes it.')


def examples():
    rows=[]
    for x in (.01,.2,.5,.8):
        J=np.ones((6,6))
        delta=(1-x)/10
        B=(1-x)*np.eye(6)+x*J
        C=B.copy()
        C[1:,1:]+=delta*(np.ones((5,5))-3*np.eye(5))
        assert np.linalg.eigvalsh(C)[0]>0
        C/=np.trace(C)
        B/=np.trace(B)
        for phase in (.1,.5,1.,1.8):
            t=np.pi*phase/np.log1p(4*x/(1-x))
            for S in labels:
                I=(0,)+S
                X=B[np.ix_(I,I)]
                Y=C[np.ix_(I,I)]
                U,V=power(4*X/np.trace(X),t),power(4*Y/np.trace(Y),t)
                assert abs(abs(U[:,0].conj()@V[:,0])-1)<1.e-12
        rows.append([x,delta,*[f'{v:.12g}' for v in
                     (C[0,0],C[1,1],np.sum(abs(np.linalg.eigvalsh(B-C)))/2)]])
    write('pointer','x shift ready_mass other_mass trace_distance',rows)
    print('160 projective ready comparisons checked on distinct faithful pointer alternatives.')


if __name__=='__main__':
    constraints()
    examples()
