"""Exact energy multiplicities and modular response of the independent records."""
from itertools import product
from math import prod,pi,log,cos,sin,hypot,atanh
import numpy as np
from scipy.linalg import expm,norm
from circulation import F,y,c,v,PI,coupling,lower,upper,write
from energy import mass

marks=(y,c,v)
words=list(product((0,1),repeat=3))
weights=[prod(z**j for z,j in zip(marks,f)) for f in words]
Q=np.diag([1.,0.])
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,1j],[-1j,0.]])
Z=2*Q-np.eye(2)


def structural():
    assert len(set(weights))==7 and weights[4]==weights[3]==y
    for i in range(3):
        assert len({w for w,f in zip(weights,words) if not f[i]})==4
    print('Independent weights',*(str(r) for r in weights))
    d=lambda x:(x-1)/(x+1)
    t=sum(d(z)*(2*coupling(z)[0]/PI[1])**2 for z in [c,v])
    u=d(y)*coupling(y)[1]**2/(1-d(y)**2)
    assert t>u and all(3290*coupling(z)[1]<PI[0]/2 for z in marks)
    print('Lower coefficient in diagonal log odds',lower(4*(t-u),16))


def seed(z,s):
    p=float(sum(mass(z))/2)
    angle=s*float(sum(coupling(z))/2)
    U=expm(1j*angle*X)
    return U@(p*np.diag([1.,float(z)]))@U.conj().T


def triple(ops):
    a,b,c0=ops
    return np.kron(a,np.kron(b,c0))


def logstate(state):
    w,U=np.linalg.eigh(state)
    return (U*np.log(w))@U.conj().T


def test(s):
    factors=[seed(z,s) for z in marks]
    rho=triple(factors)
    pinched=rho*np.equal.outer(weights,weights)
    block=pinched[np.ix_([4,3],[4,3])]
    m=np.trace(block).real
    state=block/m
    r=np.trace(state@Y).real
    b=np.trace(state@Z).real
    g=hypot(b,r)
    assert 0<g<1 and b>0 and r>0
    beta=atanh(g)*r/g
    K=logstate(state)
    chi=beta*r
    assert norm(K-(np.log((1-g*g)/4)*np.eye(2)/2+atanh(g)*(r*Y+b*Z)/g))<1e-12
    cur=1j*(Q@K-K@Q)
    assert norm(cur+beta*X)<1e-13
    assert abs(np.trace(state@cur))<1e-14
    # Isolate the effect of changing the contact while preserving the records.
    for h in (1,-1):
        j=1j*np.trace(state@(Q@(h*X)-(h*X)@Q))
        assert abs(j-r*h)<1e-14
    for a in [-pi,-1.2,-.1,0,.1,.73,pi/2,pi]:
        U=expm(1j*a*Q)
        d=U@state@U.conj().T
        j=np.trace(d@cur)
        rel=np.trace(d@(U@K@U.conj().T-K))
        assert abs(j-chi*sin(a))<1e-11*chi+1e-24
        assert abs(rel-chi*(1-cos(a)))<5e-15
    # The logarithm on the product acts by a sum of single-site terms.
    ops=[x/np.trace(x) for x in factors]
    H=sum(triple([logstate(x) if i==j else np.eye(2) for j,x in enumerate(ops)])
          for i in range(3))
    assert abs(H[4,3])==0
    assert norm(H-logstate(triple(ops)))<1e-12
    # Averaging all three records does not change the proper reduced
    # diagonal distributions, and the two signs agree on all proper subsets.
    W=(pinched-pinched.conj()).reshape((2,)*6)
    for i in range(3):
        assert norm(np.trace(W,axis1=i,axis2=i+3))<1e-29
    return [s,*[f'{z:.12g}' for z in [m,b,r,beta,chi,m*chi]]]


if __name__=='__main__':
    structural()
    data=[test(s) for s in (6,140,500,1000,1500,2000,2500,2960,3290)]
    print('At s=140',*data[1])
    print('Nine independent blocks, 72 phase rotations and both contact signs passed.')
    write('independent','s mass imbalance contrast off_diagonal susceptibility weighted',data)
