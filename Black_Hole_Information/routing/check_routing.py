"""Finite checks for modular energy and two-pass routing. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import sinh, expm1, gcd, lcm, log, pi, sqrt, exp, sin, cos

import numpy as np


# Integer volume and logarithm enclosures adapted from the continuous and calibrated-state studies.
def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


J=48
S=10**24
D=10**21
L=[1]
for i in range(1,J+2):
    L.append(lcm(i,L[-1]))


def up(a,b):
    return (a+b-1)//b


def volume(a,b):
    """Enclose the raw tracial source volume of a/b in units of 1/S."""
    lo=hi=0
    for j in range(a//b,J+1):
        for k in range(max(1,j*b//a),((j+1)*b-1)//a+1):
            l=max(j*b,k*a)
            h=min((j+1)*b,(k+1)*a)
            if l>=h:
                continue
            div=lcm(L[j],b*(L[k]//gcd(a,L[k])))
            n,d=(h-l)*b*S,h*l*div
            lo+=n//d
            hi+=up(n,d)
    return lo,hi+up(S,(J+1)*L[J+1])


V0,V1=volume(1,1)


@lru_cache(16384)
def weight(a,b):
    x,y=volume(a,b)
    u,v=volume(a*a,b*b)
    # w=2 lambda
    return 2*x*x*u*D//V1**3,up(2*y*y*v*D,V0**3)


def logbox(l,h):
    g=gcd(l,h)
    return short_log(l//g,h//g)


@lru_cache(200000)
def short_log(l,h):
    # log(h/l) = 2 atanh((h-l)/(h+l)), with ratio at most 1/3
    assert 0<l<=h<=2*l
    x,y=h-l,h+l
    s=gcd(x,y)
    x,y=x//s,y//s
    a,b=x,y
    t=0
    for k in range(1,60,2):
        t+=2*S*a//(k*b)
        a*=x*x
        b*=y*y
    assert 18*S < 8*61*3**61
    return t,t+31


@lru_cache(16384)
def psi_raw(a,b,start=1):
    low=high=0
    for j in range(max(start,a//b),J+1):
        for k in range(max(1,j*b//a),((j+1)*b-1)//a+1):
            l=max(j*b,k*a)
            h=min((j+1)*b,(k+1)*a)
            if l>=h:
                continue
            div=lcm(L[j],b*(L[k]//gcd(a,L[k])))
            u,v=logbox(l,h)
            low+=u//div
            high+=up(v,div)
    return low,high+up(S,2**(J-1))


def arithmetic():
    lam = sum(weight(3,2))/(4*D)
    normal = sum(psi_raw(1,1))/(2*S)
    V = (V0+V1)/(2*S)
    p = log(1.5)/(2*normal)
    h = 1/(12*V)
    f0 = sum(log(1+1/j)/L[j] for j in range(4,9))/normal
    delta = p*h*f0/4
    assert .0056134598 < lam < .0056134600
    assert .00018430672121 < delta < .00018430672122
    return lam,delta


def seed(order,panels):
    # Fourier transform of sin^4(pi*x) on [0,1]. No endpoints in quadrature.
    x,w=np.polynomial.legendre.leggauss(order)
    k=pi*(2*np.arange(panels)[:,None]+1+x)
    y=k/(2*pi)
    power=(3*np.sin(k/2)/(k*(y*y-1)*(y*y-4)))**2
    I=np.array([(pi*w*power*k**(j+1)).sum() for j in range(4)])
    a=sqrt(I[0]/I[2])
    N=.5*(sqrt(I[0]*I[2])/I[1]-1)
    kappa=(2*N+1)*(I[1]+a*a*I[3])/(4*a*I[1])-I[2]/(2*I[1])
    assert abs(I[1]-5*pi**3/8)<1.e-10
    # Parseval on f'' with squared norm 4*pi^4.
    assert abs(I[3]-4*pi**5)<1.e-7
    return np.r_[I,a,N,kappa]


def logarithm(a,b):
    """Enclose log(a/b) with a >= b in units 1/S by removing twos."""
    k=0
    while a>2*b:
        k+=1
        b*=2
    return [t+k*z for t,z in zip(logbox(b,a),logbox(1,2))]


def char(n):
    s=1
    for p in (2,3):
        while n%p==0:
            n//=p
            s=-s
    return s


def information():
    """Sum full and odd components, with a common upper bound on both tails."""
    z0,z1=psi_raw(1,1)
    scale=10**30
    bounds=[0,0,0,0]
    rows=[]
    count=0
    for a in range(2,257):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            count+=1
            v=volume(a,b)
            w=volume(a*a,b*b)
            x=psi_raw(a,b)
            y=psi_raw(a*a,b*b)
            logs=logarithm(a,b)
            for i,(V,Z) in enumerate(((V1,z1),(V0,z0))):
                numer=2*v[i]**5*w[i]**2*x[i]*y[i]*b*(a-b)*logs[i]*scale
                denom=V**7*Z**2*a*a*S
                term=up(numer,denom) if i else numer//denom
                bounds[i]+=term
                if char(a)*char(b)<0:
                    bounds[2+i]+=term
        if a in (2,3,4,8,16,32,64,128,256):
            tail=(Q(logarithm(a,1)[1],S)+Q(1,7))*Q(S,V0)**7/(14*a**7)
            rows.append([a,count,*bounds,up(scale*tail.numerator,tail.denominator)])
    assert count==19947
    save('curvature','height count all_low all_high odd_low odd_high tail_high',rows)
    low,hi,odd,odd_hi=[Q(k,scale) for k in bounds]
    hi+=tail
    odd_hi+=tail
    assert Q('8.13012702e-8')<low<hi<Q('8.13012706e-8')
    assert 0<odd<odd_hi<low
    print(f'Entropy curvature {float(low):.11g} to {float(hi):.11g}')
    print(f'Odd curvature {float(odd):.11g} to {float(odd_hi):.11g}')
    print(f'Odd fraction {float(odd/hi):.10g} to {float(odd_hi/low):.10g}')
    return float((low+hi)/2),float(odd_hi/low)


def clock(q,n):
    z,w=np.polynomial.legendre.leggauss(n)
    d=log((q+1)/q)
    v=d*(1+z)/2
    u=v[:,None]
    prob=w[:,None]*w*np.exp(v)*q*d/4
    assert abs(prob.sum()-1)<1.e-12
    return u,u-v,prob


def coeff(n):
    k=log(2)
    d=log(1.5)
    lam,delta=arithmetic()
    lam2=sum(weight(2,1))/(4*D)
    lam4=sum(weight(4,1))/(4*D)
    p=3*delta
    N=seed(48,256)[5]
    u,r,law=clock(2,n)
    w=np.exp(u-d)
    d2=p*(law*w*w).sum()
    assert abs(d2-p*5/(18*d))<1.e-16
    assert abs((w*law*np.sin(k*r)).sum())<2.e-15
    beta=2*lam2*p*(w*law*np.cos(k*r)).sum()/(3*sqrt(d2))
    V=(V0+V1)/(2*S)
    Z=sum(psi_raw(1,1))/(2*S)
    a=log(1.25)/(12*Z)
    t=1/(20*12*V)
    u4,r4,prob4=clock(4,n)
    p4=5*a*t*sum(log(1+1/i)/L[i] for i in range(16,25))/(16*Z)
    dx4=(12/5)*lam4*(prob4*np.sin(2*k*r4)).sum()
    vals=[p,p4,lam2,lam4,d2,beta,dx4]
    for angle in (lam*np.sin(r*d),16*lam**5*np.sin(r*d)**3):
        f=exp(-(1+2*N)/8)*np.sin(np.sin(angle))
        loss=2*np.sin(angle/2)**2
        j=2*N*(1+N)*loss
        one_minus_c=-np.expm1(-np.log1p(j)-(1+2*N)*loss/(1+j))
        debit=(law*one_minus_c).sum()*k/6
        signed=delta*lam2*(law*np.sin(r*k)*f**2).sum()
        harmonic=-p**2*p4*dx4*(law*f**2).sum()/12
        assert debit>0 and signed<0 and harmonic>0
        vals.extend([debit,signed,harmonic])
    return np.array(vals)


def coefficients():
    a=coeff(48)
    assert np.max(abs(a/coeff(24)-1))<1.e-10
    names='p_active p_four lambda_two lambda_four d2 beta dx_four debit_1 slope_1 harmonic_1 debit_5 slope_5 harmonic_5'
    for name,value in zip(names.split(),a):
        print(f'{name:14s} {value:.10g}')
    assert abs(a[8]/(-1.1057037e-16)-1)<1.e-7
    return a[5]


if __name__=="__main__":
    coefficients()
    information()
