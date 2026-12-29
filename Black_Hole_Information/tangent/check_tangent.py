"""Finite checks for calibrated modular states. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import erfc, gcd, lcm, log, pi, sqrt, exp, sin, cos

import numpy as np


# Integer volume and logarithm enclosures adapted from the continuous study.
def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


J=48
S=10**20
D=10**14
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
    for k in range(1,48,2):
        t+=2*S*a//(k*b)
        a*=x*x
        b*=y*y
    assert 18*S < 8*49*3**49
    return t,t+25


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


def information(H=256):
    z0,z1=psi_raw(1,1)
    scale=10**30
    out=[0]*4
    main=None
    tv_upper=0
    rows=[]
    freqs=[]
    for a in range(2,H+1):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            v=volume(a,b)
            w=volume(a*a,b*b)
            x=psi_raw(a,b)
            y=psi_raw(a*a,b*b)
            logs=logarithm(a,b)
            terms=[]
            for i,(V,Z) in enumerate(((V1,z1),(V0,z0))):
                # Lambda^2 p_q. The third arm is the range of w_(q^2).
                numer=v[i]**5*w[i]**2*x[i]*y[i]*b*b
                denom=V**7*Z**2*a*a
                pair=((4*numer*(a-b)**2*scale,denom*b*(a+b)),
                      (2*numer*(a-b)*logs[i]*scale,denom*b*S))
                for j,(n,d) in enumerate(pair):
                    term=up(n,d) if i else n//d
                    out[j*2+i]+=term
                    terms.append(term)
            tv_upper+=up(scale*v[1]**3*w[1]*x[1]*y[1]*b*(a-b),V0**4*z0**2*a*a)
            if (a,b)==(3,2):
                main=[Q(n,scale) for n in terms]
            # Low SLD, low entropy, high SLD, high entropy.
            freqs.append([a,b,(terms[0]+terms[2])/(2*scale),
                           (terms[1]+terms[3])/(2*scale)])
        if a in (2,3,4,8,16,32,64,128,H):
            tail=(Q(logarithm(a,1)[1],S)+Q(1,7))*Q(S,V0)**7/(14*a**7)
            tv_tail=Q(S,V0)**4/(12*a**3)
            rows.append([a,len(freqs),*out,up(scale*tail.numerator,tail.denominator),
                         tv_upper,up(scale*tv_tail.numerator,tv_tail.denominator)])
    assert len(freqs)==19947
    save('bounds','height count sld_low sld_high ent_low ent_high common_tail_upper tv_upper tv_tail_upper',rows)
    F,Fh,K,Kh=[Q(t,scale) for t in out]
    Fh+=tail
    Kh+=tail
    assert 0<F<Fh<K<Kh
    print(f'Information SLD in [{float(F):.13g}, {float(Fh):.13g}].')
    print(f'Entropy curvature in [{float(K):.13g}, {float(Kh):.13g}].')
    print(f'Retained fraction in [{float(F/Kh):.11g}, {float(Fh/K):.11g}].')
    print(f'{len(freqs)} marks, common tail below {float(tail):.5g}.')
    top=sorted(freqs,key=lambda x:-x[3])[:12]
    save('marks','a b sld entropy share',[(a,b,f,d,d/float(K)) for a,b,f,d in top])
    for a,b,f,d in top[:3]:
        print(f'{a}/{b} contributes about {d/float(K):.10%} of curvature.')
    assert Q('0.98662127')<F/Kh<Fh/K<Q('0.98662128')
    assert Q('0.98436716')<main[1]/Kh<main[3]/K<Q('0.98436717')
    print('Certified single-mark share and classical fraction.')
    return np.array(freqs),F,Fh,K,Kh,main,Q(tv_upper,scale)+tv_tail


def mass(a,b):
    """Both endpoints for the source of J_(a/b)."""
    z0,z1=psi_raw(1,1)
    return [Q(psi_raw(a,b)[i]*volume(a,b)[i]*psi_raw(a*a,b*b)[i]*b*b,
              Z*Z*V*a*a) for i,(V,Z) in enumerate(((V1,z1),(V0,z0)))]


def detector(F,Fh,K,Kh,main,tv):
    p,ph=mass(3,2)
    _,p2h=mass(9,4)
    q=Q(3,2)
    selected=p-q*p2h
    exact=(1-q*p2h/p)*main[0]
    b=selected*(1+q)/2
    # For N <= 1/4 and displacement eight, a Gaussian tail is below 1e-9.
    # exp(64/3)>1e9 follows already from 35 Taylor terms.
    term=s=Q(1)
    for i in range(1,35):
        term*=Q(64,3*i)
        s+=term
    assert s>10**9
    tail=Q(1,10**9)
    fraction=(1-2*tail)**2*b/(b+tail)
    assert b>Q('.0078') and fraction>Q('.99999986')
    assert exact/Kh>Q('.9705562')
    tv_field=Q(weight(3,2)[0],2*D)*(q-1)*selected*(1-2*tail)
    assert tv_field>Q('1.75710e-5') and tv<Q('1.92909e-5')
    assert tv_field/tv>Q('.91084')
    print(f'TV slope at field >= {float(tv_field):.11g}, optimum <= {float(tv):.11g}.')
    print(f'TV fraction lower bound {float(tv_field/tv):.10f}.')
    assert exact*fraction/Kh>Q('.970556')
    assert Q('.00626382')<p<ph<Q('.00626383')
    assert p2h<Q('.000002336')
    print(f'Start mass >= {float(selected):.11g}, one detector bin >= {float(b):.11g}.')
    print(f'Ideal, field lower ratios {float(exact/Kh):.10f}, {float(exact*fraction/Kh):.10f}.')
    # Worst allowed noise, with the analytic lower bound on source mass.
    rows=[]
    for j in range(1,81):
        amp=j/10
        sig=sqrt(.375)
        miss=.5*erfc(amp/(2*sig*sqrt(2)))
        far=.5*erfc(3*amp/(2*sig*sqrt(2)))
        obs=float(b)*(1-miss+far)+(1-2*float(b))*miss
        retained=(1-miss-far)**2*float(b)/obs
        rows.append([amp,miss,far,retained,retained*float(exact/Kh)])
    assert rows[-1][-1]>.970556
    save('field','amplitude error far_tail fraction_of_selected fraction_of_full',rows)
    return float(exact/Kh)

if __name__=='__main__':
    data,*cert=information()
    detector(*cert)
