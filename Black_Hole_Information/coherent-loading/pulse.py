"""Directed bounds for the first marked edge over a whole interval of strengths."""
from fractions import Fraction as F
from math import gcd,lcm
from pathlib import Path
import sys
import csv

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'direction'))
from arithmetic import V, BASE, SCALE, LCM, coupling, root_hi, primitive, show

if not __debug__:
    raise SystemExit('Run with assertions enabled.')


def cells(i):
    # Real reciprocal coordinates for the three arms on the forward doubling edge.
    # Upper cutoff on the third arm prevents a predecessor.
    t=(F(2),F(2),F(1,4))[i]
    for k in range(4*int(max(t,1)),16 if i==2 else 56):
        u,v=F(k,4),F(k+1,4)
        j=LCM[int(u/t)]
        modulus=lcm(LCM[int(u)],t.denominator*(j//gcd(t.numerator,j)))
        lower=primitive(v,i!=1)[0]-primitive(u,i!=1)[1]
        yield u,v,F(max(0,lower//modulus),SCALE)


def phase():
    log2=F(primitive(F(2),True)[1],SCALE)
    third=sum(w for _,_,w in cells(2))
    total=F(0)
    for a,b,p in cells(0):
        for c,d,q in cells(1):
            # Bound the phase magnitude on the rectangle by log(2) log(max ratio).
            ratio=max(b/c,d/a)
            hi=log2*F(primitive(ratio,True)[1],SCALE)
            total+=p*q*max(0,2-hi**2/2)
    return total*third/BASE[1]-1


def estimates():
    N=36
    f={}
    for a in range(2,N+1):
        for b in range(1,a):
            if gcd(a,b)==1:
                t=F(a,b)
                val=coupling(t)[1]*(root_hi(t)+root_hi(1/t))
                # Round upwards to control intermediate rational denominators.
                f[t]=f[1/t]=F(-(-val*SCALE//1),SCALE)
    # Coefficients of the first derivative require a difference, not a sum.
    d={t:v*abs(t-1)/(t+1) for t,v in f.items()}
    mass=sum(f.values())+3/(V[0]**3*N**2)
    sup=(root_hi(F(N+1))+1)/(V[0]**3*(N+1)**4)
    largest=max(max(d.values()),sup)
    second=sum(v*d.get(2/t,0) for t,v in f.items())+2*sup*mass
    assert mass<F('.056') and largest<F('.0023') and second<F('.000016')
    return mass,largest,second


def bounds(t,T,D,B,leading,top):
    assert t*T<4
    # The diagonal starts at second order, off diagonal at first.
    diag=t**2*D*T/(2*(1-t*T/3))
    rem=t*B/2+t*t*D*T*T/(6*(1-t*T/4))
    assert diag<1 and leading>rem
    return ((leading-rem)/(1+diag))**2,((top+rem)/(1-diag))**2


def main():
    T,D,B=estimates()
    phi=phase()
    assert phi>F('.9613')
    a,b=coupling(F(2))
    lower=a*phi/root_hi(F(2))
    upper=b*root_hi(F(1,2))
    print('Real part of the phase moment above',show((phi,phi))[0])
    print('T, D and second coefficient majorants',*(show((v,v))[1] for v in (T,D,B)))
    print('Coupling interval',*show((a,b)))
    # Round out the constants used in the text.
    T,D,B=F('.056'),F('.0023'),F('.000016')
    lower0,upper0=F('.000169'),F('.000176')
    assert lower>lower0 and upper<upper0
    rows=[]
    for t in (F(1,100),F(1,10),F(1,2),F(1),F(2),F(4),F(6)):
        lo,hi=bounds(t,T,D,B,lower0,upper0)
        rows.append([str(t),*show((lo,hi),18),show((hi*t*t,hi*t*t),18)[1]])
        if t==1:
            assert F('2.54e-8')<lo<hi<F('3.44e-8')
            print('For 0 < |s| <= 1, x/s^2 in',*show((lo,hi),18))
            assert lo>F(1,4*10_000_000+1)
            print('The ratio (10000001/10000000) lies in the guaranteed gap range.')
    with open('pulse.csv','w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('strength_limit x_over_s2_lower x_over_s2_upper x_upper'.split())
        writer.writerows(rows)


if __name__=='__main__':
    main()
