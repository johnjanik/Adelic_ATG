"""Outward rational lower bounds for the exact full cubic response.

The interval computation is independent of the sampled histograms.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import prod, gcd
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase-memory'))
from energy import c,v,y,ln,V,Z,state_mass,write,coupling,square_weight
from arithmetic import measure, joint, integral

S=10**28
END=512


def up(q):
    return -(-q.numerator*S//q.denominator)


def fmt(n):
    return f'{n//S}.{n%S:028d}'


@lru_cache(None)
def price(z):
    return coupling(max(z,1/z))


def exact(z,r):
    def w(i):
        return prod(measure(j!=1,pair)[i] for j,pair in
                    enumerate(zip(joint(z),joint(r))))/(V[1-i]*Z[1-i]**2)
    def kernel(i):
        lr=ln(r,1-i) if r>1 else -ln(1/r,i)
        return 2*((r-1)*ln(z,i if r>1 else 1-i)-(z-1)*lr)
    # For the lower endpoint subtract the upper log r and conversely.
    kr=[kernel(i) for i in range(2)]
    assert kr[0]<=kr[1] and (kr[0]>0 if r>z or r<1 else kr[1]<0)
    t=[w(i)*price(z)[i]*price(r)[i]*price(r/z)[i] for i in range(2)]
    bounds=[a*b for a in kr for b in t]
    return -up(-min(bounds)),up(max(bounds))


def calc(z,cap):
    # The omitted positive terms only need an upper bound for z=y, which
    # enters with a minus sign. Bound all negative tails in all three sums.
    p=state_mass(z)[1]
    assert p<=cap
    a,b=z.numerator,z.denominator
    L=up(price(z)[1])
    lo=hi=0
    plus=minus=0
    count=0
    for n in range(2,END+1):
        for j in range(1,n):
            if gcd(n,j)>1: continue
            for h,k in [(n,j),(j,n)]:
                if h*b==k*a: continue
                neg=k<h and h*b<k*a
                if z!=y and not neg and n>12: continue
                m=max(h*b,k*a)//gcd(h*b,k*a)
                # Crude probability and kernel bounds, as integer ratios.
                # log(n)+1 <= bit_length(n)+1.
                pf=min(up(cap),(2*S*(n.bit_length()+1)**2+(n*j)**2-1)//(n*j)**2)
                den=b*b*min(k,h)**2
                num=abs((h-k)*(a-b)*(h*b-k*a))
                if 8*(n-j)*den<5*j*num: num,den=8*(n-j),5*j
                denom=S*den*(n*m)**4
                cost=(25*L*pf*num+denom-1)//denom
                if n>12 and cost < (10**6 if neg else 10**10):
                    if neg: minus+=cost
                    else: plus+=cost
                else:
                    low,high=exact(z,F(h,k))
                    assert -cost<=low<=high<=cost
                    lo+=low
                    hi+=high
                    count+=1
        if n%25==0: integral.cache_clear()
    # For n>END, use 3/n^2 for mass, 2n for the absolute kernel.
    large=up(300*price(z)[1]*7**4/(7*END**7))
    # Negative contributions only have |kernel| <= (z-1)^3/4.
    neg_large=up(75*price(z)[1]*7**4*(z-1)**3/(32*END**8))
    lower=lo-minus-neg_large
    upper=hi+plus+large if z==y else None
    print(z,count,'lower',fmt(lower),'upper',fmt(upper) if upper else 'unused',flush=True)
    return lower,upper,[z,count,fmt(lo),fmt(hi),fmt(minus+neg_large),
                        fmt(plus+large) if upper else '-',fmt(lower),fmt(upper) if upper else '-']


if __name__=='__main__':
    assert __debug__
    assert 1/V[0]**3<5 and V[0]*Z[0]**2>F(1,2)
    hh=V[1]**2*square_weight(F(1))**2/Z[0]**4
    assert 5*hh<9
    rows=[calc(z,b) for z,b in [(c,F(1,2000)),(v,F(1,2000)),(y,F(1,10000))]]
    assert all(x>0 for x,_,_ in rows)
    marked=rows[0][0]+rows[1][0]-rows[2][1]
    print('Lower bound for the marked cubic coefficient',fmt(marked))
    assert marked>0
    write('cubic','ratio terms exact_lo exact_hi negative_tail positive_tail lower upper',
          [row for _,_,row in rows])
