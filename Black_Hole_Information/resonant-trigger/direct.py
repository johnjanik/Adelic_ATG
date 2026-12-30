"""Direct contact, active time and the five-period quarter-turn."""
from math import acos, cos, pi, sin, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm,norm
from clock import cell, smooth
from resources import F, PI, ln, r, q, lower, upper, write

nu,omega=np.log(1.5),np.log(1.05)
T=pi/nu
quarter=pi/(2*omega)
mid=T-quarter/10
width=T/16
p=float(cell(0))


def response(x):
    # x = mean lower probability divided by the original lower mass.
    tau=acos(max(-1,min(1,5-4*x)))/nu
    return smooth((tau-mid+width)/(2*width))


def active(t):
    return response(1.25-.25*cos(nu*t))


def area(t):
    # Primitive of active(t) by symmetry and cubic integration.
    a,b=mid-width,mid+width
    def half(x):
        if x<=a:
            return 0.
        if x>=b:
            return x-mid
        z=(x-a)/(2*width)
        return 2*width*z**3*(1-.5*z)
    k=int(t/(2*T))
    x=t-2*k*T
    return k*quarter/5+(half(x) if x<=T else quarter/5-half(2*T-x))


def certificate():
    t0,t1=PI[0]/ln(r,1),PI[1]/ln(r,0)
    u0,u1=PI[0]/(2*ln(q,1)),PI[1]/(2*ln(q,0))
    assert 4*t1<u0<u1<5*t0
    center=t0-u1/10,t1-u0/10
    assert t1/2<center[0]-t1/16 and center[1]+t1/16<2*t0/3
    assert 96**2<3*18**2*PI[0]**2
    print('Quarter time',lower(u0),upper(u1))
    print('Midpoint',lower(center[0]),upper(center[1]))
    print('Turn inside',lower(center[0]-t1/16),upper(center[1]+t1/16))
    print('Five periods',lower(10*t0),upper(10*t1))
    error2=(2*PI[1]+10*t1*ln(q,1))**2*18**2*3/(2*cell(0))
    assert error2<5919**2
    print('Squared error times records below',upper(error2,6))
    n=400000000000
    assert error2/n<F('.00936')**2 and error2/n<F('.000088')
    print('At 400 billion records the uniform error squared is below',upper(error2/n,12))
    assert abs(quad(active,0,2*T,points=[mid-width,mid+width,2*T-mid-width,2*T-mid+width])[0]-quarter/5)<1e-12
    rows=[]
    for j in range(1001):
        t=T*j/100
        f=active(t)
        a=area(t)*omega
        rows.append([f'{t/T:.2f}',f'{f:.10f}',f'{sin(pi*f/2)**2:.10f}',f'{a/(pi/2):.10f}'])
        if j%200==0:
            assert abs(f)<1e-12 and abs(a-pi*j/2000)<1e-12
        if j%200==100:
            assert abs(1-f)<1e-12
        if j>0:
            x=t-T/100
            assert abs(quad(active,x,t,epsabs=1e-11)[0]-(area(t)-area(x)))<1e-10
    write('direct','time_over_peak response bright_up phase_over_quarter',rows)
    print('The active integral and all five decoded phases passed.')


def check():
    # Three selected timing pairs. All remaining records are in the common
    # complement. Restrict to one bright and one dark logical direction.
    I=lambda d:np.eye(d,dtype=complex)
    k=np.kron
    X=np.array([[0,1],[1,0]],complex)
    Y=np.array([[0,-1j],[1j,0]])
    S=-nu/2*sum(k(k(I(2**j),Y),I(2**(2-j))) for j in range(3))
    Pi=np.diag([0.,1.])
    Q=np.diag([0.,1.])
    B=k(Pi,(I(2)-X)/2)
    F=np.diag([response((3-i.bit_count())/(1080*p)) for i in range(8)])
    assert set([0.,1.]).issubset(set(np.diag(F))) and np.any((F>0)&(F<1))
    Z=expm(1j*pi*F)
    V=k(I(8),I(4)-B)+k(Z,B)
    bare=k(I(2),Q)
    drift=k(Pi,I(2)-2*Q)
    K=k(S,I(4))
    reg=k(I(8),bare)
    corrected=omega*(reg+k(F,drift))
    H=V@(K+corrected)@V.conj().T
    contact=k(Z@S@Z.conj().T-S,B)
    residual=H-K-omega*reg-contact
    assert norm(residual,2)<=omega+1e-12
    assert norm(H@reg-reg@H)>.01
    assert norm(H-H.conj().T)<1e-12
    for i,x in enumerate(np.diag(F)):
        if x in (0.,1.):
            assert norm(residual[4*i:4*i+4,:])<1e-12
    for t in [mid,T,2*T,10*T]:
        assert norm(expm(1j*t*H)-V@expm(1j*t*(K+corrected))@V.conj().T)<2e-12
    logical=expm(1j*omega*(10*T*bare+area(10*T)*drift))
    assert norm(logical[:,::2]-np.diag([1,0,1j,0])[:,::2])<1e-12
    print('32-dimensional contact, nonconservation, plateau energy and decoded ideal gate passed.')


if __name__=='__main__':
    certificate()
    check()
