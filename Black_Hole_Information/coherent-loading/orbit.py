"""Uniform-in-strength spectral comparison on the full first doubling edge.

All inequalities use rational interval arithmetic. The large-height remainders
use divisibility in the conditional forward window, independent across arms.
"""
from fractions import Fraction as F
from math import prod, gcd
import csv
from pulse import primitive, SCALE, LCM, root_hi, show, BASE
from arithmetic import Q, measure, fraction, TAIL, DEPTH


def real_bounds():
    masses=[measure(i!=1,[q]) for i,q in enumerate(Q)]
    overhead=prod(pair[1] for pair in masses)/BASE[0]
    def log_hi(t):
        return F(primitive(t,True)[1],SCALE)
    # Arm two has density dv/v^2 / L_floor(v), v >= 2.
    excess=TAIL
    for n in range(2,DEPTH):
        excess+=(log_hi(F(n+1,n))-F(2,n*(n+1)))/LCM[n]
    # Arm three has density dv/v / (4 L_floor(4v)), v >= 1.
    deficit=TAIL
    for n in range(4,DEPTH):
        deficit+=log_hi(F(n+1,n))*(1-1/root_hi(F(n+1,4)))/(4*LCM[n])
    return overhead,excess/masses[1][0],deficit/masses[2][0]


def enclosure(above,below):
    hi,lo=2+above,1-below
    assert lo>0
    return lo,hi,((hi-lo)/(hi+lo))**2


def main():
    c,e,d=real_bounds()
    assert c<F('1.000001') and e<F('.69') and d<F('.135')
    print('Forward mass ratio, mean excess and mean deficit below',*(show((v,v))[1] for v in (c,e,d)))
    # Upper bound sum of reciprocal prime squares using 2,3 and all odd n>=5.
    half=F(1,4)+F(1,9)+F(1,25)+F(1,49)+F(1,14)
    assert half<F(1,2)
    easy=enclosure(c*e/2,c*d/2)
    assert easy[2]<F('.186')
    print('Prime union bound alone gives x below',show((easy[2],easy[2]))[1])
    # For each rational not between 1 and 2 sum its possible excess
    # or deficit. For high numerator or denominator use separate tail events.
    rows=[]
    extra=missing=F(0)
    for n in range(2,49):
        for m in range(1,n):
            if gcd(m,n)!=1:
                continue
            if n>2*m:
                r=F(n,m)
                extra+=fraction(r,False,False)[1]*(r-2)
            r=F(m,n)
            missing+=fraction(r,False,False)[1]*(1-r)
        if n in (4,8,12,16,24,32,48):
            a_tail=c*e/(n//2)
            b_tail=c*d/n
            lo,hi,x=enclosure(extra+a_tail,missing+b_tail)
            vals=[extra,missing,a_tail,b_tail,lo,hi,x]
            row=[n]+[show((v,v),14)[int(i!=4)] for i,v in enumerate(vals)]
            rows.append(row)
    assert lo>F('.99618') and hi<F('2.03030') and x<F('.116752')
    u=F('.116752')
    ratio=(1+3*u)/(1-u)
    assert ratio<F('1.529')
    assert 1000*primitive(ratio,True)[1]<613*primitive(F(2),True)[0]
    print('Last conditional eigenvalue enclosure',rows[-1][5],rows[-1][6])
    print('All pulse strengths give x below',rows[-1][7])
    with open('orbit.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('cutoff finite_excess finite_deficit excess_tail deficit_tail lower upper coherence_upper'.split())
        w.writerows(rows)

if __name__=='__main__':
    main()
