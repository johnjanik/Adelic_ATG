"""Complex gap bounds, time reversal and independent finite-dimensional checks."""
from math import pi, atan, exp, log, log10, sqrt
import numpy as np
from scipy.linalg import expm, expm_frechet, norm
from reach import write

def amplitude_bound(G,y):
    # y is the imaginary part of the dimensionless gap. G = g T.
    return exp(-2*G*G/(y+sqrt(y*y-4*G*G)))


def band(G,b,y):
    lower=amplitude_bound(G,y)-exp(-y/4)
    h=2*atan(b/y)/pi
    if lower<=0:
        return -np.inf
    return log10(2)+log10(lower/2)/h


def illustrative():
    rows=[]
    for G in [1.,2.,3.,4.,5.,6.,8.,10.]:
        for b in [0.2*pi,pi,2*pi]:
            y=4*G
            value=band(G,b,y)
            assert value<0
            rows.append([G,round(b/(2*pi),1),y,f'{value:.9f}',f'{10**value:.8g}'])
    write('band','gT half_width_over_gap imaginary_gap_T log10_error_lower error_lower',rows)
    print('Illustrative fixed-phase band bound at gT=3, B=Omega:',rows[8][-1])


def check():
    rng=np.random.default_rng(525)
    n=9
    Q=np.diag([0.]*5+[1.]*4)
    P=np.eye(n)-Q
    v=np.zeros(n,complex)
    v[:5]=rng.normal(size=5)
    v/=norm(v)
    for rep in range(12):
        # Autonomous, no reality assumption on generator; free phase is diagonal.
        A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        H=(A+A.conj().T)/5
        R=np.diag(np.exp(1j*rng.uniform(-pi,pi,n)))
        d=R@v
        partner=R@H.conj()@R.conj().T
        for M in [H,(H+partner)/2]:
            mirror=R@M.conj()@R.conj().T
            for z in [-1.,0.,.13,.92,2.]:
                U=expm(1j*(M+z*Q))
                W=expm(1j*(mirror+z*Q))
                c=np.vdot(d,U@v)
                assert abs(c-np.vdot(d,W@v))<1e-12
                p=norm(Q@expm(.375j*(M+z*Q))@v)**2
                q=norm(Q@expm(.625j*(mirror+z*Q))@v)**2
                assert abs(p-q)**2<=1-abs(c)**2+1e-12
                dU=expm_frechet(1j*(M+z*Q),1j*Q,compute_expm=False)
                dwell=np.vdot(U@v,dU@v).imag
                assert 0<=dwell<=1
                assert norm(dU@v)**2<=dwell+1e-11
        # Piecewise constant contacts challenge the damping estimate.
        B=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        K=(B+B.conj().T)/6
        g=max(norm(Q@H@P,2),norm(Q@K@P,2))
        for factor in [2.01,2.5,3.,4.,8.,32.,100.]:
            y=factor*g
            U=expm(.6j*(K+1j*y*Q))@expm(.4j*(H+1j*y*Q))
            assert norm(U,2)<=1+1e-12
            assert norm(P@U@v)>=amplitude_bound(g,y)-1e-12
            assert norm(Q@U@v)<=g/y+1e-12
    print('120 mirror, occupation and derivative comparisons passed.')
    print('84 complex-gap contraction and lower-block tests passed.')


if __name__=='__main__':
    illustrative()
    check()
