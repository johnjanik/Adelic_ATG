"""Fresh arithmetic references and the tracial component of the window state."""
from fractions import Fraction as F
from math import ceil,cos,pi,lcm,log,log2,sqrt
from common import *


def log_ratio(y):
    # y>=1, positive arctanh expansion and a geometric tail.
    z=(y-1)/(y+1)
    assert 0<=z<1
    a=2*sum(z**(2*i+1)/(2*i+1) for i in range(20))
    return a,a+2*z**41/(41*(1-z*z))


def cut():
    v=z=w=F(0)
    L=1
    for n0 in range(1,77):
        L=lcm(L,n0)
        v+=F(1,n0*(n0+1)*L)
        lo,hi=log_ratio(F(n0+1,n0))
        z+=lo/L
        w+=hi/L
    # L_n >= 2**n/(n+1) from the binomial coefficients.
    V=v+F(1,2**76)
    Z=w+F(2,2**76)
    low=log_ratio(1/(1-v/2))[0]/Z
    high=log_ratio(1/(1-V/2))[1]/z
    assert F(6219,10000)<v/Z<V/z<F(6221,10000)
    assert F(369,1000)<low<high<F(371,1000)
    print('Window trace',fmt(float(v)),'state mass',fmt(float(z)))
    print('Trace fraction',fmt(float(v/Z)),'rare bit',fmt(float(low)))
    return float(v/Z),float(high)


def bounds():
    b,p=cut()
    P,Q=arrays(.2,partition(codes(5),{0,1}))
    t=pi/(2*log(2))
    V=power(P,t)@power(Q,-t)
    U=power(P,2*t)@power(Q,-2*t)
    z=abs(np.vdot(U,V@V))/n
    d=sqrt(2-2*z)
    print('Projective distance',fmt(d),'trace error floor',fmt(d*d/18))
    assert .1733<d<.1734
    # Choose an explicit even length so half the desired budget covers the channel.
    rows=[]
    for k in range(1,10):
        delta=10.**(-k)
        L=2*ceil(2*pi/sqrt(delta))
        assert 8*(1-cos(pi/(L+1)))<=delta/2
        bits=ceil(7*log2(L+2))
        low=max(0,ceil(log(delta*18/d**2)/log(b)))
        def budget(i):
            u=i/10000
            ent=-u*log2(u)-(1-u)*log2(1-u)
            m=max(ceil(bits/(1-ent)),ceil(log(2/delta)/(2*(u-p)**2)))
            return m,u
        m,u=min(budget(i) for i in range(3711,5000))
        assert m>=low and u>p
        rows.append([fmt(delta),low,m,u,L,bits])
    write('reference','target necessary sufficient threshold length program_bits',rows)
    print('Nine numerical resource bounds at a half-turn. Counts exclude the synthesis cost.')


if __name__=='__main__':
    bounds()
