"""Finite checks for an unchanged arithmetic phase reference. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, gcd, lcm, log, pi, sqrt, exp, sin, cos, log1p, expm1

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


def reference():
    """Arithmetic weights and a lower enclosure for the invariant mass."""
    z0,z1=psi_raw(1,1)
    p0,p1=logbox(3,4)
    lower=Q(p0,3*z1)
    upper=Q(p1,3*z0)
    mlo,mhi=Q(8,9)*lower**2,Q(8,9)*upper**2
    # zeta(2) is at most its sum to 200 plus 1/200.
    zeta_hi=sum(Q(1,j*j) for j in range(1,201))+Q(1,200)
    certified=mlo/(4*Q(V1,S)*zeta_hi)
    assert certified>Q(219,100000)
    # Separate enumeration of the two cells with one common test for integrality.
    source=0
    image=0
    for j in (2,3):
        div=lcm(4,L[j])
        tmin,tmax=max(Q(1,j+1),Q(1,4)),min(Q(1,j),Q(4,9))
        assert Q(1,2) < tmin*Q(9,4) < tmax*Q(9,4) <= 1
        source+=log(tmax/tmin)/div
        image+=log(tmax/tmin)/(div*9//4)
    assert abs(source-log(4/3)/3)<1.e-15
    assert abs(image-4*source/9)<1.e-15
    m0=float((mlo+mhi)/2)
    kl=m0/(4*(V0+V1)/(2*S)*(pi*pi/6))
    assert kl>float(certified)
    print(f'Full reference mass {m0:.12g}, isolated witness {kl:.12g}')
    print(f'Isolated mass greater than {int(certified*10**8)*1.e-8:.8f}')
    rows=[]
    for n in range(0,5001,10):
        rows.append((n,-expm1(n*log1p(-kl)),-expm1(n*log1p(-m0))))
    save('availability','extra_triples isolated_lower_estimate first_order',rows)
    for n in (100,1000,2500,5000):
        print(f'{n:4} spare records, availability at least (approx.) {rows[n//10][1]:.9f}')
    return m0,kl


def fields(m0,kl):
    lam,delta=arithmetic()
    lam2=sum(weight(2,1))/(4*D)
    N=seed(48,256)[5]
    d=log(1.5)
    print(f'lambda2 {lam2:.12g}, lambda3/2 {lam:.12g}, delta {delta:.12g}, N {N:.12g}')
    def integrate(order,g):
        x,w=np.polynomial.legendre.leggauss(order)
        v=d*(x+1)/2
        r=v[:,None]-v
        prob=w[:,None]*w*np.exp(v)*d/2
        assert abs(prob.sum()-1)<1.e-13
        assert np.allclose(prob.T,np.exp(r)*prob,rtol=1.e-12,atol=0)
        odd=np.sin(r*log(2))
        a=g*lam
        l=np.sin(r*d)
        res=[]
        for theta in (a*l,16*a**5*l**3):
            f=exp(-(1+2*N)/8)*np.sin(np.sin(theta))
            base=-2*delta*lam2*np.sum(prob*odd*f)
            pair=delta*lam2*np.sum(prob*odd*f*f)
            # Independently pair positive and negative differences.
            half=r>0
            paired=-delta*lam2*np.sum((prob*odd*f*f*np.expm1(r))[half])
            assert base<0 and pair<0 and abs(pair/paired-1)<1.e-11
            res.append([base,pair,m0*pair,kl*pair,kl*base])
        return np.asarray(res)
    rows=[]
    for g in (1.,.5,.25,.125,.0625,.03125):
        vals=integrate(48,g)
        assert np.max(abs(integrate(24,g)/vals-1))<1.e-10
        for i,v in zip((1,5),vals):
            rows.append((i,g,*[f'{a:.13g}' for a in v]))
            if g==1:
                print(f'Turn {i}, full slope {v[0]:.8g}, pair per available reference {v[1]:.8g}')
                print(f'  Finite pair {v[2]:.8g}, isolated witness pair {v[3]:.8g}, reflection witness {v[4]:.8g}')
    assert abs(float(rows[0][2])/(-3.43246e-12)-1)<2.e-6
    assert abs(float(rows[1][2])/(-5.86557e-22)-1)<2.e-6
    save('response','order gain original pair_per_reference finite_pair witness_pair witness_reflections',rows)


fields(*reference())
