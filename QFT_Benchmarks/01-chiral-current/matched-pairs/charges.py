"""Conservation of the total 5-adic valuation in three-arm exchanges.

The four cells are P_0,P_1 and their J_2 images Q_0,Q_1. Subscripts
are v_5(y_1)+v_5(y_2)+v_5(y_3). Count microscopic cells once, with
separate arithmetic reweighting when the loaded state matters.
"""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, lcm, log1p, log
from pathlib import Path

HERE=Path(__file__).resolve().parent
P0,P1,Q0,Q1=product(range(2),repeat=2)


def native():
    # Away from window boundaries the chosen x ranges are in shells 2,2,1
    # and land in 1,1,4. Check the residue divisibility on both ends.
    for x,y,r in ((F(2,5),2,2),(F(2,5),2,2),(F(9,10),48,F(1,4))):
        for X,Y in ((x,y),(r*x,r*y)):
            shell=int(1/X)
            assert Y%lcm(*range(1,shell+1))==0
    def vp(x):
        n=0
        while x%5==0:
            n+=1
            x//=5
        return n
    # Exact enumeration at 5. Units on the second and third arms.
    counts=Counter()
    units=[i for i in range(25) if i%5]
    for a,b,c in product((1,5),units,units):
        tag=vp(a)+vp(b)+vp(c)
        assert tag==vp(2*a%25)+vp(2*b%25)+vp(19*c%25)  # 19 = 1/4 mod 25
        counts[tag]+=1
    assert counts=={0:400,1:400}


def matches(u,v,ratio=1):
    # ratio = reference weight of upper level / weight of lower level
    mixed,like=Counter(),Counter()
    for r in product(u,v,u,v):
        i,j,k,l=(b for b,t in r)
        t=sum(t for b,t in r)
        w=ratio**(i+j+k+l)
        if i==j and k==l:
            mixed[t]+=w
        if i==k and j==l:
            like[t]+=w
    return mixed,like


def mean(c):
    return F(sum(k*n for k,n in c.items()),sum(c.values()))


def reserve(jmax,kind):
    # Independent single-arm reservoir. Conditional on shell j, v_5
    # is floor(log_5 j) plus a geometric tail of mean 1/4.
    total=num=mgf=0.
    level=1
    z=3
    for j in range(1,jmax+1):
        level=lcm(level,j)
        mass=(log1p(1/j) if kind=="psi" else 1/(j*(j+1)))/level
        b=0
        while 5**(b+1)<=j:
            b+=1
        total+=mass
        num+=mass*(b+.25)
        mgf+=mass*z**b*4/(5-z)
    return num/total,mgf/total


def tests():
    native()
    u,v=(P0,Q0,Q1),(P0,Q0)
    m,l=matches(u,v)
    assert (m,l)==({0:4,1:4,2:1},{0:4,1:4,2:2})
    assert mean(l)-mean(m)==F(2,15)
    print("T ranks at 0,1,2:",list(sorted(m.items())),list(sorted(l.items())))
    a,b=matches(u,v,2)
    assert mean(b)-mean(a)==F(8,153)
    print("Arithmetic weights",sorted(a.items()),sorted(b.items()),"mean shift",mean(b)-mean(a))
    # The total tag is conserved even by nonstationary three-arm pulses.
    for q in (1,2,4):
        source,target=matches((P0,Q1),(P1,Q0),q)
        assert source=={2:(1+q**2)**2}
        assert target=={0:q**2,2:1+q**4,4:q**2}
        print("Opposite tags with upper weight",q,sorted(source.items()),sorted(target.items()))
    for kind in ("psi","tau"):
        mu,moment=reserve(160,kind)
        assert max(abs(a-b) for a,b in zip((mu,moment),reserve(96,kind)))<1e-13
        # Exact conversion for opposite tags under uniform cell counts.
        exact=2*log((3+1/3)/2)/log(moment)
        print(f"{kind} mean T {mu:.10g}, E 3^T {moment:.10g}, "
              f"mean cost for psi 9-to-10 {float(F(8,153))/mu:.10g}, "
              f"exact opposite-tag cost for tau {exact:.10g}")


def rows():
    for k in range(11):
        n=2**k
        fair=F(comb(2*n,n),4**n)
        def match_probability(q):
            h=q*q
            return F(sum(comb(n,j)**2*h**(2*j) for j in range(n+1)),(1+h)**(2*n))
        assert match_probability(1)==fair
        yield [n,float(fair),float(1-fair),float(1-match_probability(2)),
               float(1-match_probability(4))]


if __name__=="__main__":
    tests()
    with (HERE/"charges.csv").open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("n reachable_tau distance_tau distance_psi distance_duplicated_psi".split())
        for row in rows():
            w.writerow([f"{x:.13g}" for x in row])
