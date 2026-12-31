"""Operational test for the current with an unread binary position question."""
from math import sin,log
from itertools import permutations
import numpy as np
from scipy.linalg import expm,norm
from circulation import c,v,y,ln,coupling,write,upper,lower,F

I=np.eye(3)
P=[np.diag(x) for x in I]
cycle=[(1,0,2),(2,1,0),(0,2,1)]


def pulse(m,s,phases=None):
    levels=[F(1),m,y]
    ratios=list(map(float,levels))
    G=np.array([[0 if a==b else float(sum(coupling(max(a/b,b/a)))/2)
                 for a in levels] for b in levels])
    if phases is not None:
        V=np.diag(np.exp(1j*phases))
        G=V@G@V.conj().T
    W=expm(1j*s*G)
    R=W@np.diag(ratios)@W.conj().T
    H=W@np.diag(np.log(ratios))@W.conj().T
    return R/sum(ratios), H, W, G


def flux(rho,H,i,j):
    return 2*(rho[i,j]*H[j,i]).imag


def pinch(rho,k):
    return P[k]@rho@P[k]+(I-P[k])@rho@(I-P[k])


def probability(rho,H,k,i,t):
    U=expm(1j*t*H)
    return (U@pinch(rho,k)@U.conj().T)[i,i].real


def factor(m,p,t):
    # Difference between the two pulse polarities divided by 2t times
    # the derivative. p is in unnormalized weight units.
    if t==0:
        return 1.
    a,b=log(m),log(y/m)
    m,h=float(m),float(y)
    r=(p-(1+m)/2)*sin(a*t)+(p-(h+m)/2)*sin(b*t)-(p-(1+h)/2)*sin((a+b)*t)
    return r/(t*((h-1)*a-(m-1)*(a+b))/2)


def bounds(m):
    a0,a,b,B=ln(m,0),ln(m,1),ln(y/m,1),ln(y,1)
    k=((y-1)*a0-(m-1)*B)/2
    coef=(y-1)*(a**3+b**3+B**3)/(6*k)
    assert k>0 and coef<F('1.143')
    print('Slope denominator lower and error coefficient upper',m,lower(k,11),upper(coef,10))


def test():
    n=0
    for m in [c,v]:
        bounds(m)
        S=float(1+m+y)
        for s in [6,140,550,1000,1500,2000,2500,2960,2971,3290]:
            rho,H,W,G=pulse(m,s)
            rev,K,_,_=pulse(m,-s)
            gauge,L,_,_=pulse(m,s,np.array([.31,-.8,.2]))
            J=flux(rho,H,1,0)
            assert norm(H@rho-rho@H)<1e-14
            assert abs(J+flux(rev,K,1,0))<1e-14
            # Simple nonzero modular gaps plus cyclicity of each position.
            levels=[F(1),m,y]
            assert len({a/b for a,b in permutations(levels,2)})==6
            assert np.min(np.abs(W))>0
            H0=np.diag(np.log(list(map(float,levels))))
            # Energy debit relative to the original state, in nats.
            cost=np.trace(rho@(H-H0)).real
            assert cost>0 and abs(cost-np.trace(rev@(K-H0)).real)<1e-14
            for i,j,k in permutations(range(3)):
                cur=flux(rho,H,i,j)
                assert abs(cur-(J if (i,j,k) in cycle else -J))<1e-14
                assert abs(cur-flux(gauge,L,i,j))<1e-14
                assert abs(cur-flux(rho,H-H0,i,j))<1e-14
                R=pinch(rho,k)
                assert abs((1j*(H@R-R@H))[i,i]-cur)<1e-14
                # An intrinsic expression using only the modular derivation.
                delta=1j*(H@P[i]-P[i]@H)
                assert abs(np.trace(rho@(P[j]@delta+delta@P[j]))+cur)<1e-14
                for t in [.01,.25,.5,1.,7.,15.]:
                    p1,p2=probability(rho,H,k,i,t),probability(rev,K,k,i,t)
                    r=factor(m,S*rho[k,k].real,t)
                    assert abs(p1-p2-2*t*cur*r)<2e-14
                    if t<=.5:
                        assert abs(r-1)<1.143*t*t
                    n+=1
        rho,H,_,_=pulse(m,140)
        rev,K,_,_=pulse(m,-140)
        delta=probability(rho,H,2,1,.5)-probability(rev,K,2,1,.5)
        print('At s=140, time 1/2, conditional probability split',m,f'{delta:.11g}')
    print(n,'finite-time tests of both orderings passed.')


def curves():
    rows=[]
    for s in range(0,3291,5):
        x=[]
        for m in [c,v]:
            r,H,_,_=pulse(m,s)
            x.append(flux(r,H,1,0))
        rows.append([s,*[f'{z:.12g}' for z in x]])
    write('current','s c_first v_first',rows)
    rows=[]
    for m in [c,v]:
        r,H,_,_=pulse(m,140)
        K=float(1+m+y)*r[2,2].real
        J=flux(r,H,1,0)
        for j in range(401):
            t=j/20
            g=factor(m,K,t)
            rows.append([m,t,f'{g:.11g}',f'{2*t*J*g:.11g}'])
    write('readout','middle t factor difference',rows)


if __name__=='__main__':
    test()
    curves()
