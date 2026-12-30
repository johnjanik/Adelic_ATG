"""Necessary clock counts and finite checks independent of the big-bank limit."""
import numpy as np
from scipy.linalg import expm, norm
from itertools import combinations
from math import pi
from estimate import F, r, u, v, w, q, ln, ceil, mass, coupling, write, upper

def necessary():
    rows=[]
    for z,fixed in [(r,True),(u,True),(v,False),(w,False),(q,False)]:
        h=140 if fixed else 3290
        p=mass(z)[1]
        x=min(F(1),h*coupling(z)[1])
        c=p*(z-1)**2*x*x/(1+z)
        assert 0<c<1
        for eps in [F(1,100),F(1,10000)]:
            n=ceil(ln(1/(4*eps*(1-eps)),0)*(1-c)/(2*c))
            rows.append([z,'140' if fixed else '6 to 3290',float(eps),upper(c,22),n])
            if eps==F(1,100):
                print(z,'one missing bank, necessary at 1 percent:',n)
    write('necessary','ratio strength error infidelity_upper necessary_copies',rows)


I=np.eye(2,dtype=complex)
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Q=np.diag([0.,1.])
V=np.array([[0.,0.],[1.,0.]])
kron=np.kron


def source():
    # Exact two-level blocks, no favorable renormalization.
    for z in [r,u,v,w,q]:
        p=float(mass(z)[0])
        k=float(coupling(z)[0])
        omega=np.log(float(z))
        rho=p*np.diag([1.,float(z)])
        for s in ([140] if z==r else [6,140,3290]):
            U=expm(1j*s*k*X)
            old=1j*V.T
            a=p*float(z-1)*np.sin(2*s*k)/2
            state=U@rho@U.conj().T
            assert a>0
            for t in [0,2.718,20.,131.]:
                T=expm(1j*t*omega*Q)
                live=T@state@T.conj().T
                assert abs(np.trace(old@live)-a*np.exp(1j*omega*t))<1e-18
                for part in [(old+old.conj().T)/2,(old-old.conj().T)/(2j)]:
                    assert abs(np.trace(part@part@live)-p*(1+float(z))/4)<1e-18
    print('All five sources, complex orientation and second moments passed.')


def ports():
    P=np.ones((4,4))/4
    I4=np.eye(4)
    gate=I4+(1j-1)*P
    plus=np.array([1.,1.,1j,1j])/2
    minus=plus.conj()
    rng=np.random.default_rng(9031)
    psi=rng.normal(size=(20,4,2,3))+1j*rng.normal(size=(20,4,2,3))
    psi/=norm(psi)
    for i,A in enumerate(combinations(range(6),3)):
        sites=[0]+[j for j in range(1,6) if (j in A)!=(0 in A)]
        assert len(sites)==4
        for s in [0.,1.]:
            W=kron(I4-s*P,I)+s*kron(P,X)
            Q0=kron(I4,Q)
            assert norm(W@Q0@W-Q0-s*kron(P,I-2*Q))<1e-12
            out=(W@W)@psi[i].reshape(8,3)
            assert norm(out-psi[i].reshape(8,3))<1e-12
        assert norm((gate@plus)[:2])<1e-13
        assert norm((gate@minus)[2:])<1e-13
        assert abs(norm(plus[:2])-norm(minus[:2]))<1e-13
    print('All twenty port lists, both flag levels, a reference and the two-site witness passed.')


def linear():
    from scipy.integrate import solve_ivp
    for omega,mu,g in [(.41,.05,.08),(.3,.3,.2),(.1,.7,.21),(.4,.1,.15*np.sqrt(3))]:
        d=mu-omega
        a=np.hypot(d,2*g)
        assert abs((expm(1j*2*pi/a*(d*Q+g*X)))[0,0]-np.exp(1j*pi*(1+d/a)))<1e-12
        def derivative(t,U):
            z=g*np.exp(1j*omega*t)
            return (1j*(mu*Q+z*V+z.conjugate()*V.T)@U.reshape(2,2)).flatten()
        sol=solve_ivp(derivative,(0,2*pi/a),I.flatten(),rtol=2e-11,atol=2e-13,dense_output=True)
        for t in np.linspace(0,2*pi/a,21):
            theory=expm(1j*t*omega*Q)@expm(1j*t*(d*Q+g*X))
            assert norm(sol.sol(t).reshape(2,2)-theory)<3e-9
        assert abs(abs(sol.sol(pi/a)[1])**2-4*g*g/(a*a))<1e-9
    print('Linear exchange, detuning, return phase and transfer checked by independent ODE integration.')


def locality():
    # Between count layers k-1 and k the largest singular value is known exactly.
    for n in range(3,11):
        k=(n+1)//2
        source=[i for i in range(1<<n) if i.bit_count()==k-1]
        dest=[i for i in range(1<<n) if i.bit_count()==k]
        M=np.array([[(i^j).bit_count()==1 for i in source] for j in dest],float)
        assert abs(norm(M,2)-np.sqrt(k*(n-k+1)))<1e-10
    print('Eight incidence norms across the decision boundary passed.')


if __name__=='__main__':
    necessary()
    source()
    ports()
    linear()
    locality()
