"""System, flag and external-reference checks throughout the modular wait."""
import numpy as np
from locality import K, I, S, E, P, Q, flag, controlled, target, write, fmt, contact, matrices, words, ports


def projector(v):
    return np.outer(v,v.conj())


def system(v,n,k):
    w=v.reshape(n,k)
    return w@w.conj().T


def dist(a,b):
    return np.linalg.norm(a-b,ord='nuc')/2


def pair_test():
    b=np.ones(4)/2
    d=np.array([1.,-1.,0.,0.])/np.sqrt(2)
    X=flag(.837)
    z=np.array([1.,0.])
    u=X@z
    W=controlled(S,X)
    # Use reference x system x flag ordering.
    bv=K(z,b)
    dv=K(np.array([0.,1.]),d)
    psi=(bv+dv)/np.sqrt(2)
    cross=2*np.outer(dv,bv)
    rows=[]
    for m in range(17):
        t=m*np.pi/8
        U=K(E,W)
        wait=K(np.eye(8),P+np.exp(1j*t)*Q)
        v=wait@U@K(psi,z)
        signal=v.conj()@K(cross,X)@v
        port=system(v,8,2)
        assert abs(np.trace(port@cross))<1e-13
        assert abs(signal-np.exp(1j*t))<1e-13
        goal=K(E,target(t))@psi
        assert np.linalg.norm(U@v-K(goal,z))<1e-13
        err0=dist(port,projector(goal))
        assert abs(err0-.5)<1e-13
        rows.append([m,fmt(signal.real),fmt(signal.imag),fmt(err0),fmt(np.linalg.norm(U@v-K(goal,z)))])
    write('coherence','eighths_of_pi joint_cos joint_sin port_distance decoded_error',rows)
    rows=[]
    for w in [0,1/100,1/10,1/4,1/2,21/41,3/4,1]:
        f=np.sqrt(1-w)*z+np.sqrt(w)*u
        v=K(E,W)@K(psi,f)
        vis=abs(np.trace(system(v,8,2)@cross))
        wait=K(np.eye(8),P+1j*Q)
        recovered=K(E,W)@wait@v
        goal=K(E,target(np.pi/2))@psi
        delta=dist(system(recovered,8,2),projector(goal))
        assert abs(delta-w)<1e-13 and abs(vis-2*np.sqrt(w*(1-w)))<1e-13
        rows.append([fmt(w),fmt(vis),fmt(delta)])
    write('visibility','upper_probability optimal_visibility quarter_turn_error',rows)
    print('Encoded quadratures, entangled input, reduced state and inverse passed at 17 times.')
    print('Visibility envelope saturated at eight choices of initial occupation.')


def competing():
    X=flag(.283)
    forward=controlled(S,X)
    reverse=controlled(I-S,X)
    start=K(np.eye(4),np.array([[1],[0]]))
    for m in range(17):
        t=m*np.pi/8
        H=K(I,P+np.exp(1j*t)*Q)
        f=start.T@forward@H@forward@start
        r=start.T@reverse@H@reverse@start
        assert np.linalg.norm(f-target(t))<1e-13
        assert np.linalg.norm(r-np.exp(1j*t)*target(-t))<1e-13
        assert np.max(abs(abs(f)**2-abs(r)**2))<1e-13
        balanced=(np.ones(4)/2+np.array([1.,-1.,0.,0.])/np.sqrt(2))/np.sqrt(2)
        delta=dist(projector(f@balanced),projector(r@balanced))
        assert abs(delta-abs(np.sin(t)))<1e-13
    print('Competing lower-source clocks agree on positions and separate perfectly at the quarter-turn.')


def all_words():
    rng=np.random.default_rng(2306)
    # Three different address phases, a five-dimensional external reference.
    psi=rng.normal(size=(3,20,4,5))+1j*rng.normal(size=(3,20,4,5))
    psi/=np.linalg.norm(psi)
    worst=0
    for t in (0,np.pi/2,np.pi,1.24,7.3):
        V=np.empty((3,20,4,2,5),complex)
        for i,phi in enumerate([.283,-1.3,2.87]):
            X=flag(phi)
            for j,(a,C) in enumerate(zip(words,ports)):
                _,R=matrices(a,C)
                U=K(R,E)@contact(X)@K(R.conj().T,E)
                V[i,j]=(U@K(I,P+np.exp(1j*t)*Q)@U@K(psi[i,j],np.array([[1],[0]]))).reshape(4,2,5)
        desired=np.einsum('ij,awjr->awir',target(t),psi)
        worst=max(worst,np.linalg.norm(V[:,:,:,0,:]-desired),np.linalg.norm(V[:,:,:,1,:]))
    assert worst<1e-13
    print('Three addresses and an external reference across all 80 inputs passed, error below 1e-13.')


if __name__=='__main__':
    pair_test()
    competing()
    all_words()
