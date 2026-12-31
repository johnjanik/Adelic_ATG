"""An autonomous, resonant four-level exchange with no admission sectors."""
from math import pi, sqrt, ceil
import numpy as np
from scipy.linalg import expm, expm_frechet, norm
from scipy.integrate import solve_ivp
from reach import F,PI,one_clock,write,r,u,v,w

# Clock units omega=1; variable mu is expressed in units of omega.
T=2*pi
A=(np.ones((4,4))-np.eye(4))/4
Q=np.diag([0.,1.,0.,1.])
L=np.diag([0.,1.,2.,3.])
psi=np.eye(4)[:,0]


def formula(sign,mu,t):
    d=mu-1
    R=np.hypot(1,d)
    c=(np.exp(-1j*t*sign/4)+np.exp(1j*(sign/4+d/2)*t)*
       (np.cos(R*t/2)-1j*d/R*np.sin(R*t/2)))/2
    p=np.sin(R*t/2)**2/(2*R**2)
    return c,p


def phase_cost():
    # The zero flag-diagonal contact has real lower return at resonance.
    P=np.eye(4)-Q
    for sign in [-1,1]:
        B=sign*(P@A@P+Q@A@Q)
        W=sign*A-B
        assert abs(T*norm(B,2)-pi/2)<1e-12
        assert abs(expm(1j*T*W)[0,0].imag)<1e-12
        U=expm(1j*T*sign*A)
        assert abs(U[0,0]+1j*sign)<1e-12
    rng=np.random.default_rng(613)
    for _ in range(120):
        X=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        V=X+X.conj().T
        B=P@V@P+Q@V@Q
        W=V-B
        B*=rng.uniform(0,pi/2)/norm(B,2)
        xi=P@(rng.normal(size=4)+1j*rng.normal(size=4))
        xi/=norm(xi)
        assert abs(np.vdot(xi,expm(1j*W)@xi).imag)<1e-12
        c=np.vdot(xi,expm(1j*(W+B))@xi)
        assert abs(c.imag)<=np.sin(norm(B,2))+1e-12
    print('120 resonant phase bounds and saturation at both exchange signs passed.')


def effective():
    for sign in [-1,1]:
        U,dU=expm_frechet(1j*T*sign*A,1j*T*Q)
        assert norm(U+1j*sign*np.eye(4))<1e-12
        assert abs((dU[0,0]/U[0,0]).imag-T/4)<1e-12
        for mu in [0.,.317,.8,1.,1.2,1.551,2.]:
            # Independent evolution in the laboratory frame.
            def f(t,x):
                D=np.diag(np.exp(1j*t*np.arange(4)))
                return 1j*(L+(mu-1)*Q+sign*D@A@D.conj().T)@x
            sol=solve_ivp(f,(0,T),psi.astype(complex),method='DOP853',
                          rtol=1e-12,atol=1e-14,dense_output=True)
            for t in np.linspace(0,T,41):
                x=sol.sol(t)
                c,p=formula(sign,mu,t)
                assert abs(x[0]-c)<2e-10 and abs(norm(Q@x)**2-p)<2e-10
    print('574 laboratory frame checks and both exact nominal slopes passed.')
    rows=[]
    for d in np.linspace(-1.,1.,201):
        c,p=formula(-1,1+d,T)
        rows.append([*[f'{x:.10f}' for x in [1+d,c.real,c.imag,abs(c),p,abs(c-1j*np.exp(1j*d*T/4))]]])
    write('detuning','gap_ratio real imag visibility final_upper deviation',rows)
    rows=[]
    for j in range(401):
        x=j/400
        c,p=formula(-1,1,T*x)
        gate=int(.25<x<.5)
        rows.append([f'{x:.5f}',gate,f'{p:.10f}',f'{c.real:.10f}',f'{c.imag:.10f}'])
    write('history','fraction target four_level real imag',rows)
    print('Nominal middle probability',formula(-1,1,3*T/8)[1])
    print('Mean absolute history error',3/8-1/(4*pi))


def microscopic():
    # Six two-state sensor factors. A nonzero illustrative coherence keeps
    # the unnormalized interaction numerically manageable in this check.
    I=np.eye(2)
    number=np.diag([0.,1.])
    lo=1j*np.array([[0.,1.],[0.,0.]])
    a=.4
    sig=np.array([[.5,1j*a],[-1j*a,.5]])
    def product(items):
        out=np.ones((1,1))
        for item in items:
            out=np.kron(out,item)
        return out
    rho=product([sig]*6)
    K=sum(val*product([number if j==i else I for j in range(6)])
          for i,val in enumerate([1.7,.7]*3))
    H0=np.kron(L,np.eye(64))+np.kron(np.eye(4),K)
    contact=np.zeros_like(H0,dtype=complex)
    for m in [1,2,3]:
        Z=product([lo/a,lo.conj().T/a]*m+[I]*(6-2*m))
        assert abs(np.trace(rho@Z)-1)<1e-11
        assert abs(np.trace(product([I/2,sig]*3)@Z))<1e-11
        term=np.kron(np.diag(np.ones(4-m),-m),Z)
        contact-=(term+term.conj().T)/4
    assert norm(contact@H0-H0@contact)<1e-10
    mean=np.einsum('iajb,ba->ij',contact.reshape(4,64,4,64),rho)
    assert norm(mean+A)<1e-11
    for t in [.043,.41,1.23]:
        assert norm(expm(1j*t*(H0+contact))-expm(1j*t*H0)@expm(1j*t*contact))<5e-11
    print('256-dimensional microscopic resonance, active mean and missing-bank zeros passed.')


def pricing():
    rows=[]
    for z,y,fixed in [(r,u,True),(v,w,False)]:
        p,a=one_clock(z,fixed)[1:3]
        q,b=one_clock(y,fixed)[1:3]
        cz,cy=z*p/a**2,y*q/b**2
        for err in [F(1,10),F(1,100),F(1,1000)]:
            scale=ceil(7*(3*PI[1]/err)**2)
            n,m=ceil(scale*cz),ceil(scale*cy)
            delta2=((1+cz/n)*(1+cy/m))**3-1
            assert (3*PI[1])**2*delta2<=err**2
            rows.append([z,y,'140' if fixed else '6 to 3290',float(err),n,m,3*(n+m)])
            if err==F(1,100):
                print('Sufficient count for 0.01 joint error',z,y,3*(n+m))
    write('samples','alpha beta strength error alpha_per_group beta_per_group total',rows)


if __name__=='__main__':
    phase_cost()
    effective()
    microscopic()
    pricing()
