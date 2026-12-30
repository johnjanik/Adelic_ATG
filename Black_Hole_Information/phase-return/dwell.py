"""Test phase response by changing only the physical flag splitting."""
import numpy as np
from math import pi
from scipy.linalg import expm, expm_frechet
from spin import setup
from estimate import write


def check():
    rows=[]
    for n in [1,3,5,7]:
        M,g,psi=setup(n,'second')
        S=np.diag(g)
        K=M.toarray()
        T=2*pi
        # For these pure inputs the bright path starts in the lower frame.
        assert np.linalg.norm(S@psi)<1e-13
        for mu in [0,.25,.5,.75,1.,1.5,2.]:
            H=K+mu*S
            U,dU=expm_frechet(1j*T*H,1j*T*S)
            c=np.vdot(psi,U@psi)
            deriv=np.vdot(psi,dU@psi)
            generator=-1j*U.conj().T@dU
            dwell=np.vdot(psi,generator@psi).real
            # Independent quadrature of the physical upper population.
            nodes,weights=np.polynomial.legendre.leggauss(100)
            val,vec=np.linalg.eigh(H)
            states=vec@((vec.conj().T@psi)[:,None]*np.exp(1j*val[:,None]*(1+nodes)*T/2))
            integral=weights@(g@abs(states)**2)*T/2
            assert abs(dwell-integral)<5e-12
            assert abs(deriv-1j*c*dwell)**2<=(1-abs(c)**2)*dwell*(T-dwell)+2e-12
            if mu==0:
                assert abs(c-1)<1e-12 and abs(deriv-1j*pi/2)<1e-11
            if abs(c)>.1:
                rate=(deriv/c).imag
                bound=np.sqrt(max(0.,1-abs(c)**2)*dwell*(T-dwell))/abs(c)
                rows.append([n,mu,*[f'{x:.12g}' for x in [abs(c),rate,dwell,bound]]])
            # Direct evaluation of the upper block, independent of derivative.
            assert np.linalg.norm(expm(1j*T*H)@psi-U@psi)<1e-11
    write('dwell','copies_per_axis probe_over_clock visibility phase_derivative dwell_time deviation_bound',rows)
    print('28 physical dwell integrals and Frechet derivatives agree with the visibility bound.')
    print('Four odd bank sizes have exact initial slope pi/2 in dimensionless gap units.')


if __name__=='__main__':
    check()
