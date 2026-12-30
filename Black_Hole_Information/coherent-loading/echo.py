"""Measure address distinguishability during the wait and test single-flag reversal."""
import sys
from pathlib import Path
from math import prod,log
from register import *
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'generation'))
from bounds import phase_integral, BASE, Q


def moment(k,depth):
    return sum((-1)**back * prod(
        phase_integral(d, back, i!=1, angle, depth)
        for i,(d,angle) in enumerate(zip(Q, (k*log(2),-k*log(2),0))))
               for back in (False,True))/float(sum(BASE)/2)


def address():
    values=[moment(k,56) for k in (1,2)]
    assert all(abs(values[k-1]-moment(k,44))<1.e-10 for k in (1,2))
    f,g=values
    # k uses log(v_1/v_2), the negative of the recorded real log coordinate.
    print('First and second moment magnitudes:',fmt(abs(f)),fmt(abs(g)))
    print('Purified address distances, bright vs dark and distinct dark:',
          fmt(np.sqrt(1-abs(f*g)**2)),fmt(np.sqrt(1-abs(g)**4)))
    # Replacing the address by a fresh draw before the inverse. Work in the
    # energy basis and compare with the ideal pure output on the ready input.
    a=abs(f*g)**2
    b=abs(g)**4
    gram=np.array([[1,a,a,a],[a,1,b,b],[a,b,1,b],[a,b,b,1]])
    rho=H@(gram/4)@H
    keep=(4+6*a+6*b)/16
    assert np.linalg.eigvalsh(gram).min()>=0 and abs(keep-rho[0,0])<1.e-12
    print('Ready fidelity after an independent address redraw:',fmt(keep))
    assert abs(abs(f)-.9746988577)<1.e-9


def flag():
    rows=[]
    # Conditional phases can be different on all unreported addresses.
    rng=np.random.default_rng(1092)
    D=np.diag(np.exp(1j*rng.uniform(-np.pi,np.pi,size=3)))
    p=np.diag([1,0])
    q=np.diag([0,1])
    Y=np.kron(np.array([[0,0],[1,0]]),D)
    W=np.kron(S,Y+Y.conj().T)+np.kron(I-S,np.eye(6))
    assert np.linalg.norm(W@W-np.eye(24))<1.e-13
    # The two initial flag levels induce inverse clocks on the system.
    for m in range(17):
        t=m*np.pi/8
        free=np.kron(p+np.exp(1j*t)*q,np.eye(3))
        U=np.kron(I,free.conj().T)@W@np.kron(I,free)@W
        desired=np.kron(target(t),np.kron(p,np.eye(3)))+np.kron(target(-t),np.kron(q,np.eye(3)))
        assert np.linalg.norm(U-desired)<1.e-13
        if m%8==0:
            assert np.linalg.norm(U-np.kron(target(t),np.eye(6)))<1.e-13
        # A balanced superposition of a bright and a dark vector witnesses
        # the half-diamond error against the desired forward motion.
        v=(np.ones(4)/2+np.array([1,-1,0,0])/np.sqrt(2))/np.sqrt(2)
        forward,reverse=target(t)@v,target(-t)@v
        diff=np.outer(reverse,reverse.conj())-np.outer(forward,forward.conj())
        dist=np.linalg.norm(diff,ord='nuc')/2
        assert abs(dist-abs(np.sin(t)))<1.e-12
        wrong=2/3
        rows.append([m,fmt(dist),fmt(wrong*dist),fmt((1-wrong)*dist)])
    write('flag','eighths_of_pi reverse_distance heavy_wrong light_wrong',rows)
    print('Controlled pulse tested at 17 times on both initial levels and all address blocks.')


if __name__=='__main__':
    address()
    flag()
