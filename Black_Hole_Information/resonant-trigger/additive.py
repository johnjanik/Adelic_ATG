"""Exact single-record reduction for an additive receiver and rational error bounds."""
import numpy as np
from scipy.linalg import expm
from math import pi, sin, cos
from clock import cell
from resources import PI, write, upper, ln, r

p=float(cell(0))
nu=np.log(1.5)
Y=np.array([[0.,-1j],[1j,0.]])
K=-nu*Y/2
active=p*np.diag([1,1.5])
idle=p*(1.25*np.eye(2)-.25*Y)


def formulas(phi,theta):
    h=p*sin(theta/2)**2
    delta=1-cos(phi)
    re=-2.5*h*delta
    # Output z-1 to retain precision before exponentiation.
    return re+1j*p*sin(theta)*delta/4,re-.5j*h*sin(phi)


def check():
    for x in [.017,.32,1.,1.71,2.,4.271]:
        for theta in [.008,.4,2.8,4.]:
            Z=np.diag([np.exp(1j*theta),1])
            bare=expm(1j*x*pi*K/nu)
            driven=expm(1j*x*pi*(Z@K@Z.conj().T)/nu)
            for sig,delta in zip([active,idle],formulas(x*pi,theta)):
                exact=np.trace(sig@(bare.conj().T@driven-np.eye(2)))
                assert abs(exact-delta)<2e-16
                assert abs(1+delta)<=1+1e-15
    print('48 single-cell comparisons with direct matrix exponentials passed.')


def response(n,x):
    phi=pi*x
    theta=2*pi/(n*p)
    vals=[]
    for delta in formulas(phi,theta):
        # Use log1p in real arithmetic for the modulus.
        a,b=delta.real,delta.imag
        vals.append(np.exp(n*(.5*np.log1p(2*a+a*a+b*b)+1j*np.arctan2(b,1+a))))
    return vals


def limit(n):
    b=PI[1]
    return 5*b*b/(n*cell(0))+b*(2*b/(n*cell(0)))**2/6+b*b/(2*n)


def report():
    rows=[]
    for n in [20000,100000,200000,1000000,2000000,6172221,10000000,200000000,1000000000]:
        z,w=response(n,1)
        cap=limit(n)/2
        for x in np.linspace(0,2,1001):
            a,i=response(n,x)
            target=np.exp(1j*pi*sin(pi*x/2)**2)
            assert max(abs(a-target),abs(i-1))<=2*float(cap)+1e-12
        rows.append([n,f'{.5*(1+z.real):.12g}',f'{.5*(1-w.real):.12g}',
                     f'{abs(z):.12g}',upper(cap,13)])
        if n in [2000000,200000000]:
            print('n',n,'uniform reduced half-diamond error below',upper(cap,12))
    write('additive','copies peak_miss peak_false sensor_overlap_modulus uniform_bound',rows)
    print('Sum of receiver term norms at most',upper(PI[1]*ln(r,1)/cell(0),10))
    rows=[]
    for j in range(401):
        x=j/200
        ideal=sin(pi/2*sin(pi*x/2)**2)**2
        z,w=response(2000000,x)
        a,i=response(100000,x)
        rows.append([f'{x:.3f}',*[f'{y:.10f}' for y in
                     [ideal,.5*(1-z.real),.5*(1-w.real),.5*(1-a.real),.5*(1-i.real)]]])
    write('wave','time_over_peak ideal active_2m idle_2m active_100k idle_100k',rows)


if __name__=='__main__':
    check()
    report()
