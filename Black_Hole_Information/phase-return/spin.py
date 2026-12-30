"""Finite collective spin model, with the trigger present throughout the run."""
from math import comb, pi, sqrt
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm, norm
from estimate import write

I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Q=np.diag([0.,1.])
kron=np.kron


def setup(n,rule):
    # Work in the X and Y measurement bases. Index j counts the positive results.
    b=np.sqrt(np.arange(1,n+1)*np.arange(n,0,-1))*(-.5)
    tr=sp.diags([b,b],[-1,1],shape=(n+1,n+1),format='csr')
    one=sp.eye(n+1,format='csr')
    K=sp.kron(tr,one,format='csr')+sp.kron(one,tr,format='csr')
    j=np.arange(n+1)
    u=np.zeros(n+1)
    u[-1]=1.
    y=np.array([sqrt(comb(n,int(i))/2**n) for i in j])
    y=y*np.exp(1j*(n-2*j)*pi/4)
    psi=kron(u,y)
    x,y=np.meshgrid(j/n-.5,j/n-.5,indexing='ij')
    S=(x<0)
    if rule=='second':
        S=S&(y>0)
    elif rule=='narrow':
        S=S&(y>0)&(x+y<0)
    else:
        assert rule=='negative'
    return K,S.flatten().astype(float),psi


def small():
    # Compare to the untransformed physical bright block with the two flag levels.
    K,S,psi=setup(3,'second')
    K=K.toarray()
    d=len(S)
    P=np.diag(S)
    V=kron(np.eye(d)-P,I)+kron(P,X)
    assert norm(V@V-np.eye(2*d))<1e-14
    assert norm(V@kron(psi,[1,0])-kron(psi,[1,0]))<1e-14
    for w,mu in [(1.,1.),(np.log(1.5),np.log(1.05))]:
        full=V@kron(w*K,I)@V+kron(np.eye(d),mu*Q)
        assert norm(V@full@V-kron(w*K,I)-mu*(kron(P,I-2*Q)+kron(np.eye(d),Q)))<1e-13
        for a in [.13,pi/2,2.3,pi,2*pi]:
            t=a/w
            b=expm(1j*t*(w*K+mu*P))@psi
            actual=expm(1j*t*full)@kron(psi,[1,0])
            assert norm(actual-V@kron(b,[1,0]))<3e-13
            free=expm(1j*a*K)@psi
            x,y=np.meshgrid(np.arange(4)/3-.5,np.arange(4)/3-.5,indexing='ij')
            assert abs(np.vdot(free,(x+1j*y).flatten()*free)-np.exp(1j*a)/2)<1e-13
    print('Two flag levels, two energy ratios, five times and the measured free wave passed.')


def evolve(K,S,psi,strength):
    P=sp.diags(S,shape=K.shape,format='csr')
    # Dimensionless time phi = omega*t. The two branches share the same pulse.
    dark=expm_multiply(1j*K,psi,start=0,stop=2*pi,num=9)
    bright=expm_multiply(1j*(K+strength*P),psi,start=0,stop=2*pi,num=9)
    for d,b in zip(dark,bright):
        assert max(abs(norm(d)-1),abs(norm(b)-1))<1e-9
        up=np.vdot(b,S*b).real
        loaded=np.vdot(d,S*b)
        decoded=np.vdot(d,(1-S)*b)
        assert abs(loaded+decoded-np.vdot(d,b))<1e-12
        yield up,loaded,decoded


def convergence():
    rows=[]
    for n in [1,3,7,15,31,63,127]:
        K,S,psi=setup(n,'second')
        trajectory=list(evolve(K,S,psi,1.))
        mid=trajectory[3][0]
        up,_,z=trajectory[-1]
        err=sqrt(2-2*z.imag)
        print('n',n,'mid-load %.7f final-up %.7f decoded %.7f%+.7fi error %.7f'%
              (mid,up,z.real,z.imag,err))
        for j,(p,l,c) in enumerate(trajectory):
            row=[j/4,p,l.real,l.imag,c.real,c.imag]
            rows.append([n]+[f'{x:.10f}' for x in row])
    write('spin','copies_per_axis angle_over_pi upper loaded_real loaded_imag decoded_real decoded_imag',rows)
    assert mid>.999 and z.imag>.98 and up<.005


def contrast():
    rows=[]
    for name in ['second','negative','narrow']:
        K,S,psi=setup(31,name)
        for mu in [0.,.5,1.]:
            tr=list(evolve(K,S,psi,mu))
            p,_,z=tr[-1]
            if mu==0:
                assert abs(z-1)<1e-10 and abs(p)<1e-10
            rows.append([name,mu,f'{p:.10f}',f'{z.real:.10f}',f'{z.imag:.10f}'])
    write('alternatives','rule probe_over_clock final_upper decoded_real decoded_imag',rows)


if __name__=='__main__':
    small()
    convergence()
    contrast()
