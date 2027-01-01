"""Exact sector ranks and asymptotic charges for fixed-format records."""
from fractions import Fraction as F
from math import log2, comb
from pathlib import Path
from itertools import product
import csv

HERE=Path(__file__).resolve().parent


def multiply(p,q):
    c=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            c[i+j]+=a*b
    return c


def polypower(v,n):
    a=[1]
    while n:
        if n%2:
            a=multiply(a,v)
        n//=2
        if n:
            v=multiply(v,v)
    return a


def check(n):
    # Degree k is half the total level occupation.
    source=polypower([1,4,4],n)
    target=polypower([1,5,4],n)
    assert sum(source)==9**n and sum(target)==10**n
    ratio=max(F(b,a) for a,b in zip(source,target))
    assert ratio==F(target[n],source[n])
    assert F(9,8)**n<=ratio<=(2*n+1)*F(9,8)**n
    assert source[n]==2**n*comb(2*n,n)
    assert sum(target[i]*2**(2*n-i) for i in range(2*n+1))==18**n
    return [n,log2(ratio)/n,log2(9/8),log2(10/9),log2(5/4)]


def rate_checks():
    # For all small ternary lists compare the tilt with the sharp
    # independently tagged histogram formula.
    for u in product(range(1,4),repeat=3):
        for v in product(range(1,4),repeat=3):
            a=[x*y for x,y in zip(u,v)]
            t=[F(x,y) for x,y in zip(u,v)]
            lo,hi=min(t),max(t)
            bound=(hi+lo)**2/(4*lo*hi)
            for p in ([F(x,sum(a)) for x in a],[F(1,3)]*3):
                assert sum(x*y for x,y in zip(p,t))*sum(x/y for x,y in zip(p,t))<=bound
            assert F(1,2)*(hi+lo)*F(1,2)*(1/hi+1/lo)==bound
    print("729 pairs of ternary lists verified at the histogram extremum")
    # c_i=i with i=0,...,2m and a single doubled level at i=m.
    for m in (1,10,100,1000):
        peak=F(1,m+1)
        r=1+peak*(1-peak)/2
        print(f"Middle of {2*m+1} labels: total-charge price {log2(r):.10g}, "
              f"histogram price {log2(9/8):.10g} bits")
        if m<=10:
            s=[1]*(2*m+1)
            s[m]=2
            t=[i*i for i in s]
            source=multiply(s,s)
            target=multiply(t,[1]*len(s))
            for n in (1,2,4,8):
                a,b=polypower(source,n),polypower(target,n)
                assert r**n<=max(F(y,x) for x,y in zip(a,b))


if __name__=="__main__":
    rate_checks()
    with (HERE/"rates.csv").open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("n finite_log_ratio collective unconstrained separate".split())
        for k in range(10):
            row=check(2**k)
            print(f"n={row[0]:3} maximum occupation log-ratio per block {row[1]:.11g}")
            w.writerow([f"{x:.14g}" for x in row])
