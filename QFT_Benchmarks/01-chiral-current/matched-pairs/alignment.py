"""Prepare an independent bank by matching opposite disagreements.

No parameter of the signal or the blank law occurs in the routing rule.
The calculation is on resolved classical levels. A fresh recorded/control
environment is allowed. In particular this is NOT a reversible relabelling
of the visible bank alone.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import comb, log2, sqrt
from pathlib import Path
import csv

HERE=Path(__file__).resolve().parent
q=F(2,3)
p=F(1,2)


def match(x,y,order):
    out=list(y)
    for i,j in combinations(order,2):
        if x[i]!=out[i] and x[j]!=out[j] and out[i]!=out[j]:
            out[i],out[j]=out[j],out[i]
    assert sum(out)==sum(y)
    assert sum(a!=b for a,b in zip(x,out))==abs(sum(x)-sum(y))
    return tuple(out)


def types(n):
    return [F(comb(n,k)*2**k,3**n) for k in range(n+1)]


def slope(n,k,law):
    # Reference joint probability I=1 and output anchor=1 conditional on K=k.
    joint=sum(min(k,l)*mass for l,mass in enumerate(law))/n
    return (joint-q*F(k,n))/(q*(1-q))


def enumerate_words(n):
    words=list(product((0,1),repeat=n))
    orders=list(permutations(range(n)))
    counts=defaultdict(int)
    for x,y in product(words,repeat=2):
        for order in orders:
            counts[x[0],match(x,y,order)]+=2**(sum(x[1:])+sum(y))
    law=types(n)
    for signal in (0,p,q,1):
        for z in words:
            actual=F(counts[0,z]*(1-signal)+counts[1,z]*signal,
                     3**(2*n-1)*len(orders))
            k=sum(z)
            active=F(k,n)+slope(n,k,law)*(signal-q)
            expected=law[k]*(active if z[0] else 1-active)/comb(n-1,k-z[0])
            assert actual==expected
            if signal==q:
                assert actual==F(2**k,3**n)
    print("Enumerated every ordered comparison for",n,"positions on two banks")


def finite_coins(n):
    # Uniformly choose which majority disagreements to fix, rejecting the
    # incomplete last group of coin words. Count the exact dyadic transition.
    words=list(product((0,1),repeat=n))
    den=2**(n+5)
    counts=defaultdict(int)
    for x,y in product(words,repeat=2):
        groups=[[j for j in range(n) if x[j]==v and y[j]!=v] for v in (0,1)]
        small,large=sorted(groups,key=len)
        choices=list(combinations(large,len(small)))
        repeat,fail=divmod(den,len(choices))
        assert fail*32<den
        wt=2**(sum(x[1:])+sum(y))
        counts[x[0],y]+=wt*fail
        for selected in choices:
            z=list(y)
            for i,j in zip(small,selected):
                z[i],z[j]=z[j],z[i]
            assert sum(y)==sum(z)
            counts[x[0],tuple(z)]+=wt*repeat
    for z in words:
        assert counts[0,z]+2*counts[1,z]==den*2**sum(z)*3**n
    print("Finite coins preserved the exact reference on",n,"positions")


def divergence(a,b):
    if a==b:
        return 0.
    return sum(float(x)*log2(float(x/y)) for x,y in ((a,b),(1-a,1-b)) if x)


def experiment(n):
    law=types(n)
    # E[min(k,L)] from the cumulative binomial weights. Exact until logs.
    first=mean=F(0)
    tail=F(1)
    delta=0.
    for k,w in enumerate(law):
        first+=k*w
        tail-=w
        c=((first+k*tail)/n-F(k,n)*q)/(q*(1-q))
        assert 0<=c<=1
        mean+=w*c
        base=F(k,n)
        a=base+c*(p-q)
        assert 0<=a<=1
        delta+=float(w)*divergence(a,base)
    if n<=12:
        diff=sum(abs(k-l)*w*z for k,w in enumerate(law) for l,z in enumerate(law))
        assert 1-mean==diff/(2*n*q*(1-q))
    assert float(1-mean)<=1/sqrt(float(2*n*q*(1-q)))
    assert divergence(q+mean*(p-q),q)<=delta+1e-14
    target=float(q-p)
    error=divergence(p,q)-delta
    assert -1e-14<=error<=divergence(p,q)+1e-14
    return [n,float(mean),float(2*q*(1-q)*(1-mean)),target-error,error]


if __name__=="__main__":
    for n in range(1,5):
        enumerate_words(n)
    for n in range(1,7):
        finite_coins(n)
    for n in (3,6,12,30,300):
        k=2*n//3
        assert comb(n-1,k)==comb(n-1,k-1)//2
    with (HERE/"alignment.csv").open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("n retained_contrast reference_mismatch response_bits error_bits".split())
        for n in (1,2,3,4,6,8,16,32,64,128,256,512,1024,2048):
            result=experiment(n)
            if n in (1,3,16,128,512,2048):
                print("Bank size, contrast, mismatch, bits, error",*[f"{x:.11g}" for x in result])
            w.writerow([f"{x:.14g}" for x in result])
