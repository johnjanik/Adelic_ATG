"""Check the two match laws on the 192 arithmetic cells, including duplication.

Condition on the first three depth bands. Under psi the band and bin
are uniform and the within-band depth offset is uniform. Work in units w.
"""
from fractions import Fraction as F
from math import pi, erf, sqrt
from pathlib import Path
from itertools import product
import csv
import cmath

HERE=Path(__file__).resolve().parent
PLUS=(28,41,27)
MINUS=(36,23,37)


def verify():
    # Conditional Haar band weights are proportional to 25,20,16.
    for counts in (PLUS, MINUS):
        assert sum(counts)==96
        assert sum(c*t for c,t in zip(counts,(25,20,16)))==32*61
    print("Both label probabilities equal 1/2 under both functionals")
    for copies in (1,2):
        # Duplicated addresses agree on band and bin. Depth offsets are fresh.
        m,l=laws(copies)
        assert sum(m.values())==sum(l.values())==4*96**4
        var_m,var_l=variance(m,copies),variance(l,copies)
        var0=F(2*copies*copies,3)+F(copies,12)
        assert var_m==4*(var0-F(copies,96)**2)
        assert var_l==4*(var0+F(copies,96)**2)
        sep=phase(m,l,copies,pi/copies)
        exact=1/(8*pi**4) if copies==1 else 32/pi**8
        assert abs(sep-exact)<1e-14
        clt=erf(sqrt(2*var0/var_m))-erf(sqrt(2*var0/var_l))
        print(f"{4*copies} arms: phase bound {sep:.11g}, variance / w^2 "
              f"{var_m} vs {var_l}, limiting CLT bound {clt:.11g}")
        yield [4*copies,sep,float(var_m),float(var_l),clt]


def laws(copies):
    m,l={},{}
    for x in product(range(3),repeat=4):
        k=sum(x)*copies
        for signs in product(range(2),repeat=4):
            n=1
            for j,sign,kind in zip(x,signs,(PLUS,MINUS,PLUS,MINUS)):
                n*=kind[j] if sign else 64-kind[j]
            i,j,s,t=signs
            if i==j and s==t:
                m[k]=m.get(k,0)+n
            if i==s and j==t:
                l[k]=l.get(k,0)+n
    return m,l


def variance(law,copies):
    mean=F(sum(k*v for k,v in law.items()),sum(law.values()))
    assert mean==4*copies
    return sum((k-mean)**2*v for k,v in law.items())/sum(law.values())+F(4*copies,12)


def phase(m,l,copies,t):
    # Characteristic function of the sum of 4*copies continuous offsets.
    factor=((cmath.exp(1j*t)-1)/(1j*t))**(4*copies)
    def cf(law):
        return sum(cmath.exp(1j*t*k)*v for k,v in law.items())/sum(law.values())
    return abs(factor*(cf(m)-cf(l)))/2


if __name__=="__main__":
    with (HERE/"depth.csv").open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("arms phase_distance variance_mixed variance_like clt_distance".split())
        w.writerows([f"{x:.13g}" for x in row] for row in verify())
