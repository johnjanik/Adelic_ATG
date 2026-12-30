"""Restriction to the pointer-generated algebra and the information in the full corner."""
from fractions import Fraction
import numpy as np
from encoder import words, labels, partners, write

ids=np.array([(0,)+partners(w) for w in words])
d=np.array([[len(set(a)-set(b)) for b in words] for a in words])
E=np.equal.outer(ids.ravel(),ids.ravel()).astype(np.int64)
F=np.kron(d,np.ones((4,4),dtype=np.int64))


def local_algebra():
    # Matrix units supported on the ten lists and repeated on both orientations.
    p=np.arange(6)
    coeff=(ids.ravel()[:,None]==p).astype(int)
    arrows={}
    nonzero=0
    for j in p:
        for k in p:
            arrows[j,k]=np.kron(np.eye(20,dtype=int),np.ones((4,4),dtype=int))*np.outer(coeff[:,j],coeff[:,k])
    P=arrows[0,0]
    for S in labels:
        Y=P.copy()
        for j in S:
            Y=Y@arrows[0,j]@arrows[j,0]
        assert Y.trace()==2
        for j in (0,)+S:
            for k in (0,)+S:
                Z=arrows[j,0]@Y@arrows[0,k]
                assert np.count_nonzero(Z)==2
                nonzero+=1
    print(nonzero,'matrix units generated from the compressed pointer positions and exchanges.')


def exact_series(T,L,k):
    # Arrays indexed by power of x are coefficients of nT and nL, with n the dimension.
    n=len(T[0])
    def log(Y):
        B=[np.zeros_like(Y[0])]+Y[1:]
        P=[a.copy() for a in B]
        out=[np.zeros_like(Y[0]) for _ in Y]
        # Common denominator 60 suffices through sixth degree.
        for i in range(1,k+1):
            for j in range(i,k+1):
                out[j]+=(-1)**(i+1)*(60//i)*P[j]
            P=[sum((P[j-a]@B[a] for a in range(1,j-i+1)),np.zeros_like(Y[0])) for j in range(k+1)]
        return out
    diff=[a-b for a,b in zip(log(T),log(L))]
    return [Fraction(sum(int(np.trace(T[i]@diff[j-i])) for i in range(j+1)),n*60)
            for j in range(k+1)]


def series():
    I=np.eye(4,dtype=np.int64)
    k=6
    A=[(F==j)*E+(F==j-1)*(1-E) for j in range(k+1)]
    B=[(F==j)*E for j in range(k+1)]
    H=[I,1-I]+[0*I]*(k-1)
    C=[I]+[0*I]*k
    full=exact_series(A,B,k)
    local=exact_series(H,C,k)
    assert [a-b for a,b in zip(full,local)] == [0,0,0,0,Fraction(19,4),-Fraction(95,4),Fraction(1819,20)]
    write('series','power joint local difference',[[i,a,b,a-b] for i,(a,b) in enumerate(zip(full,local))])
    print('Joint relative entropy coefficients:',*[str(s) for s in full])
    print('Local relative entropy coefficients:',*[str(s) for s in local])


def spectral(A,func):
    v,U=np.linalg.eigh(A)
    return (U*func(v))@U.T


def sample():
    rows=[]
    for x in (.02,.03,.05,.1,.2,.4,.6,.8,.9):
        T=x**F*(E+x*(1-E))/80
        L=x**F*E/80
        G=np.kron(np.eye(20),(1-x)*np.eye(4)+x*np.ones((4,4)))
        assert abs(np.trace(L@G)-1)<1.e-13
        cost=np.trace(T@(spectral(T,np.log)-spectral(L,np.log)))
        local=np.trace(T@spectral(G,np.log))
        exact=((1+3*x)*np.log1p(3*x)+3*(1-x)*np.log1p(-x))/4
        assert abs(local-exact)<1.e-13 and cost>exact
        Z=np.trace(spectral(spectral(L,np.log)+spectral(G,np.log),np.exp))
        assert Z<1 and -np.log(Z)<cost-exact+1.e-14
        Y=spectral(L,np.sqrt)@spectral(G,np.sqrt)
        val=1.-.5*np.linalg.norm(Y-Y.T)**2
        assert Z<=val+1.e-13<1 and abs(val-np.trace(Y@Y))<1.e-13
        rows.append([x,*[f'{z:.8g}' for z in (cost,exact,cost-exact,-np.log(Z),-np.log(val))]])
    write('entropy','x joint_nats local_nats gap_nats Gibbs_bound commutator_bound',rows)
    print('Nine direct matrix checks of the strict entropy gap and its Gibbs bound.')


if __name__=='__main__':
    local_algebra()
    series()
    sample()
