"""Bounds for the first nonzero digit measurement.

The integer shell routine comes from the matter sector study at a52c434.
Tables are rounded displays. The strict numerical tests use fractions.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, lcm
from itertools import combinations


J=48
S=10**22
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


@lru_cache(None)
def weight(a,b):
    x,y=volume(a,b)
    u,v=volume(a*a,b*b)
    return 2*x*x*u, 2*y*y*v


def first_digit(k,p):
    while k%p==0:
        k//=p
    return k%p


def surviving(a,p):
    if a<p:
        return
    x=first_digit(a,p)
    if a%p:
        for b in range(p,a,p):
            if first_digit(b,p)==x and gcd(a,b)==1:
                yield b
    for b in range(x,a,p):
        if gcd(a,b)==1:
            yield b


def run(save,log_step):
    rows,depths=[],[]
    for p in (2,3,5,7,11,17,23,31,43,61,89,127,181,251):
        assert all(p%k for k in range(2,p))
        for a in range(2,101):
            assert sorted(surviving(a,p))==[b for b in range(1,a)
                if gcd(a,b)==1 and first_digit(a,p)==first_digit(b,p)]
        H=max(160,8*p)
        lo=hi=count=0
        for a in range(p,H+1):
            keep=list(surviving(a,p))
            assert p*len(keep)<=2*a
            for b in keep:
                x,y=weight(a,b)
                lo+=x
                hi+=y
                count+=1
        tail=Q(2*S**3,V0**3*p*H*H)
        lower=Q(lo,V1**3)
        upper=Q(hi,V0**3)+tail
        assert 0<lower<upper
        assert lower<=Q(2*S**3,V0**3*p*(p-1)**2)
        if p==31:
            assert Q('2.730e-6') < lower < upper < Q('7.529e-6')
        if p==251:
            assert Q('2.31e-9') < lower < upper < Q('1.136e-8')
        rows.append([p,p-1,H,count,float(lower),float(upper),float(tail),
                     float(lower*(p-1)**3),float(upper*(p-1)**3)])
        for r in range(1,13):
            j=2+(p**r-1).bit_length()
            log_hi=sum(log_step(k)[1] for k in range(1,j))
            bound=(Q(1,2**(j-2))+log_hi/p**r)/Q('0.96857')
            if p==31 and r==6:
                assert bound<Q('5e-9')
            depths.append([p,r,j,float(min(1,bound))])
        if p in (2,3,7,31,127,251):
            print(f'Prime {p}. Speed excess {float(lower):.8g} to {float(upper):.8g}.')
    save('monitoring','prime labels height retained excess_lo excess_hi tail scaled_lo scaled_hi',rows)
    save('depth','prime digits J weight_upper',depths)
    # Multiplicity bound in the finite collision proof.
    for m in [1,2,3,5,10,25,50,100]:
        counts={}
        for b,a in combinations(range(2*m,4*m),2):
            q=Q(a,b)
            counts[q]=counts.get(q,0)+1
        assert all(q.numerator*v<=4*m and 1<q<2 for q,v in counts.items())
    print('Checked 1,386 digit filters against enumeration and 8 collision counts.')
    return rows,depths
