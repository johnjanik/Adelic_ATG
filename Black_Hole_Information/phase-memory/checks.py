"""Independent matrix checks of the channels, clock, signed loop and energy bounds."""
from math import pi,sqrt,cos,sin,log
import numpy as np
from scipy.linalg import expm,norm
from stream import channel
from energy import c,v,y,write
from universal import plans

rng=np.random.default_rng(463)

def density(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    z=x@x.conj().T
    return z/np.trace(z)


def elementary(n,i,j):
    a=np.zeros((n,n))
    a[i,j]=1
    return a


def td(x,y):
    return np.abs(np.linalg.eigvalsh(x-y)).sum()/2


def reduced(X,n,d):
    return np.trace(X.reshape(n,d,n,d),axis1=1,axis2=3)


def fisher(r,h):
    b=1j*(h@r-r@h)
    return np.trace(b@np.linalg.solve(r,b)).real


def trial(g,h,m,a,phi,theta,x):
    # Real phase convention in stream.py, extended by a diagonal rotation.
    l,u=m
    seed=np.array([[l,1j*a],[-1j*a,u]],complex)
    seed=np.pad(seed,((0,1),(0,1)))
    seed[2,2]=1-u-l
    L=elementary(3,0,1)
    V=np.exp(1j*phi)*elementary(4,h,g)
    W=np.kron(V,L)
    U=expm(1j*theta*(W+W.conj().T))
    J=np.kron(x,seed)
    exact=reduced(U@J@U.conj().T,4,3)
    P=np.eye(4,dtype=complex)
    P[h,h]=np.exp(1j*phi)
    r=np.array(channel(g,h,l,u,a,theta,4).tolist(),complex)
    out=P@(r@(P.conj().T@x@P).flatten()).reshape(4,4)@P.conj().T
    assert norm(out-exact)<1e-12
    ideal=expm(theta*a*(V-V.conj().T))
    assert td(ideal@x@ideal.conj().T,exact)<=(max(m)+a*a)*theta**2+1e-13
    H=elementary(3,1,1)
    assert abs(fisher(seed,H)-(l+u)*a*a/(l*u-a*a))<1e-10
    HH=np.kron(np.eye(4),H)+np.kron(elementary(4,h,h),np.eye(3))
    assert norm(U@HH-HH@U)<1e-13
    assert abs(fisher(J,HH)-fisher(x,elementary(4,h,h))-fisher(seed,H))<1e-8
    assert fisher(out,elementary(4,h,h))<=fisher(J,HH)+1e-10


def tests():
    for i in range(64):
        l,u=rng.uniform(.12,.4,2).tolist()
        a=rng.uniform(-.99,.99)*sqrt(l*u)
        trial(*rng.choice(4,2,replace=False).tolist(),(l,u),a,rng.uniform(-pi,pi),
              rng.uniform(-1,1),density(4))
    print('64 complex channel, phase, error and Fisher tests passed.')


def loops():
    T=elementary(2,0,1)
    N=elementary(2,1,1)
    I=np.eye(2)
    L=np.kron(T,np.kron(T.T,T.T))
    H=log(y)*np.kron(N,np.kron(I,I))+log(c)*np.kron(I,np.kron(N,I))+log(v)*np.kron(I,np.kron(I,N))
    assert norm(H@L-L@H)<1e-14
    for s in [1,-1]:
        seed=np.array([[.52,.4j*s],[-.4j*s,.48]])
        R=np.kron(seed,np.kron(seed,seed))
        for t in [0,.5,43.,100.]:
            U=expm(1j*t*H)
            r0=U@R@U.conj().T
            assert abs(np.trace(r0@L)-1j*s*.4**3)<1e-13
            flux=1j*np.trace(r0@(np.kron(N,np.eye(4))@(L+L.T)-(L+L.T)@np.kron(N,np.eye(4))))
            assert abs(flux-2*s*.4**3)<1e-13
    rows=[]
    for j in range(121):
        angle=j*pi/60
        for sign in [1,-1]:
            state=np.eye(4,dtype=complex)[:,0]
            for (g,h,z),turn in plans['polarity']:
                x=sign*np.exp(1j*(log(z)*36.1+(angle if z==y else 0)))*elementary(4,h,g)
                state=expm(pi*float(turn)*(x-x.conj().T))@state
            p=abs(state[1])**2
            assert abs(p-(1+sign*cos(angle))/2)<1e-13
            rows.append([j/120,sign,round(p,12)])
    write('fringe','fraction polarity flag',rows)
    print('8 invariant loop currents and 242 phase comparisons passed.')


def clock(n):
    # n+1 memory slots and n input packets, each a physical qubit.
    # Restrict the clock labels to the sector containing one marker.
    size=2**(2*n+1)
    shape=(2,)*(2*n+1)
    grid=np.arange(size).reshape(shape)
    H=np.zeros(((n+1)*size,)*2,complex)
    path=np.eye(size,dtype=complex)
    numbers=np.array([i.bit_count() for i in range(size)])
    for j in range(n):
        peer=n+1+j
        collision=np.eye(size,dtype=complex)
        pair=np.indices(shape)
        a=grid[(pair[j]==0)&(pair[peer]==1)]
        b=grid.swapaxes(j,peer)[(pair[j]==0)&(pair[peer]==1)]
        angle=.38*(-1)**j
        collision[a,a]=collision[b,b]=cos(angle)
        collision[a,b]=collision[b,a]=1j*sin(angle)
        move=collision[grid.swapaxes(j,j+1).flatten(),:]
        assert norm((numbers[:,None]-numbers)*move)<1e-13
        path=move@path
        H[(j+1)*size:(j+2)*size,j*size:(j+1)*size]=2*sqrt((j+1)*(n-j))/(n+1)*move
    U=expm(1j*pi*(n+1)/4*(H+H.conj().T))
    assert norm(U[-size:,:size]-1j**n*path)<1e-11
    assert norm(U[:-size,:size])<1e-11
    print('Clock dimension',len(H),'passed perfect transfer and conservation.')


def resonance():
    # The two endpoints have the same free energy, but there are six
    # intermediate orderings of the three independent marked flips.
    from itertools import permutations
    from energy import coupling
    marks=[y,c,v]
    omega=np.array([log(z) for z in marks])
    gaps=omega*np.array([-1,1,1])
    denoms=[1/(p*(p+r)) for p,r,_ in permutations(gaps)]
    assert abs(sum(denoms)) < 1e-12
    I=np.eye(2)
    flip=elementary(2,0,1)+elementary(2,1,0)
    A=elementary(2,1,1)
    for gain in [1,10,50]:
        g=np.array([float(sum(coupling(z))/2)*gain for z in marks])
        blocks=[om*A+strength*flip for om,strength in zip(omega,g)]
        Hamiltonian=sum(np.kron(i,np.kron(j,k)) for i,j,k in
                        [(blocks[0],I,I),(I,blocks[1],I),(I,I,blocks[2])])
        cap=np.prod(2*g/np.hypot(omega,2*g))
        for time in [.001,1,100,1e4]:
            U=expm(1j*time*Hamiltonian)
            i,j,k=[expm(1j*time*h) for h in blocks]
            assert norm(U-np.kron(i,np.kron(j,k)))<1e-10
            assert abs(U[3,4])<=cap+1e-12
        print('Gain, uniform transition amplitude bound (midpoint)',gain,f'{cap:.10g}')
    print('Six orderings cancel. All 12 independent resonant trials passed.')


def energy():
    for _ in range(72):
        k=8
        vals=rng.uniform(-1.5,1.5,k)
        h=np.diag(np.exp(vals))
        G=rng.uniform(0,.1,(k,k))
        G=np.tril(G,-1)
        G=G+G.T
        s=rng.uniform(0,12)
        U=expm(1j*s*G)
        K=np.diag(vals)
        cost=np.trace((h-U@h@U.conj().T)@K).real
        assert abs(cost-(.5*np.vdot(U@K-K@U,U@h-h@U)).real)<1e-12
        assert cost<=.5*s*s*norm(G@h-h@G)*norm(G@K-K@G)+1e-12
        edge=abs(sin(s*G[0,1]))
        leak=norm(G[:2,2:])**2
        assert abs(U[1,0])**2>=edge**2-s*s*edge*leak-1e-12
    print('72 orbit energy and leakage checks passed.')


if __name__=='__main__':
    tests()
    loops()
    for n in [1,2,3]:
        clock(n)
    energy()
    resonance()
