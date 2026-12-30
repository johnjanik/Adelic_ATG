"""Tests outside the 441 scalar models and an independent entangled-input check."""
from common import *
from scipy.linalg import expm


def general():
    # Two-dimensional operator entries with complex, list-dependent polarizations.
    # Along the segment the trace stays fixed and the cross-list part is linear.
    rng=np.random.default_rng(9318)
    V2=np.kron(V,np.eye(2))
    X=rng.normal(size=(40,40))+1j*rng.normal(size=(40,40))
    D=X@X.conj().T/40+np.eye(40)
    D*=20/np.trace(D).real
    same=np.kron(missing==0,np.ones((2,2)))
    original=D.copy()
    D0=D*same
    M=np.kron(missing,np.ones((2,2)))
    labels=np.arange(80)//4
    T=np.kron(np.equal.outer(np.ravel(ports),np.ravel(ports)),np.ones((2,2)))
    rows=[]
    for x in (.2,.6):
        c,a=1-x,1+3*x
        G=np.kron(c*one+4*x*Pi,np.eye(2))
        t=np.pi/np.log(a/c)
        for f in (0.,.0001,.005,.05,1.):
            D=D0+f*(original-D0)
            idx=(2*labels[:,None]+np.arange(2)).ravel()
            # Build the physical blocks directly from the allowed labels.
            joint=D[np.ix_(idx,idx)]/n
            Q=T*joint
            P=(c*T+x)*joint
            assert abs(np.trace(P)-1)<1.e-12 and abs(np.trace(Q)-1)<1.e-12
            assert np.linalg.norm(P-c*Q-4*x*V2@D@V2.T/n)<1.e-13
            assert np.linalg.norm(V2.T@(P-a*Q)@V2-x*D*M/n)<1.e-13
            nu=np.maximum(0,np.linalg.eigvalsh(P-a*Q)).sum()
            pred=expm(1j*t*logarithm(G))
            actual=expm(1j*t*logarithm(P))@expm(-1j*t*logarithm(Q))
            err=np.linalg.norm(pred-actual,2)
            floor=min(np.linalg.eigvalsh(P)[0],np.linalg.eigvalsh(Q)[0])
            bound=6*np.sqrt(2)*abs(t)*nu/(x*floor)
            assert err<=bound+1.e-11
            if f==.0001:
                assert 0<err<bound<.1
            assert (nu<1.e-11)==(err<1.e-11)==(f==0)
            assert np.linalg.norm(P@Q-Q@P)>1.e-10 or f==0
            rows.append([x,f,*map(fmt,(floor,nu,err,bound))])
    write('operator','pulse mixing floor advantage error raw_bound',rows)
    print('Ten complex 160-dimensional cases checked against the order and perturbation identities.')


def trace_bound():
    # A direct test of the maximally entangled trial. Compare its three-time
    # infidelity to the lower bound for an arbitrary finite tracial component.
    rng=np.random.default_rng(2026)
    A=np.diag([1.,-1.])
    B=np.array([[0.,1.],[1.,0.]])
    def target(t):
        return expm(1j*t*A)@expm(-1j*t*B)
    t,s=.51,.77
    U=target(t+s).conj().T@target(t)@target(s)
    d2=2-abs(np.trace(U))
    assert d2>0
    phi=np.eye(2)/np.sqrt(2)
    for m in (2,4,7):
        for _ in range(4):
            H=rng.normal(size=(2*m,2*m))+1j*rng.normal(size=(2*m,2*m))
            H=(H+H.conj().T)/2
            p=rng.uniform(.1,1,size=m)
            p/=p.sum()
            errors=[]
            for u in (t,s,t+s):
                R=expm(1j*u*H)
                ideal=target(u)@phi
                prob=0.
                for k in range(m):
                    incoming=np.einsum('ab,j->ajb',phi,np.eye(m)[k]).reshape(2*m,2)
                    actual=(R@incoming).reshape(2,m,2)
                    amp=np.einsum('ab,ajb->j',ideal.conj(),actual)
                    prob+=p[k]*np.vdot(amp,amp).real
                Y=np.einsum('aiaj->ij',(np.kron(target(u).conj().T,np.eye(m))@R).reshape(2,m,2,m))/2
                assert abs(prob-np.sum(abs(Y)**2*p[None,:]))<2.e-13
                errors.append(1-prob)
            assert max(errors)>=min(p)*m*d2/18
    print('Twelve independent joint generators tested on a reference-entangled input.')


if __name__=='__main__':
    general()
    trace_bound()
