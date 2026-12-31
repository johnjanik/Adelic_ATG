"""Rational certificates for accumulation, including blanks in the input stream."""
from math import ceil, factorial, isqrt
from dataclasses import dataclass
from energy import (F, q, r, u, v, w, mass, coupling, ln, lower_sin, PI, lower,
                    upper, root_upper, write, SCALE)


def sqrt_lo(x):
    return F(isqrt(x.numerator*SCALE**2//x.denominator),SCALE)


def sin_bounds(lo,hi):
    # The first positive lobe includes the turnover of the 3/2 signal.
    assert 0 <= lo <= hi < PI[0]
    low = lower_sin(min(lo,PI[0]-hi))
    if lo <= PI[1]/2 and hi >= PI[0]/2:
        return low,F(1)
    x = min(hi,PI[1]-lo)
    return low,min(F(1),lower_sin(x)+x**17/factorial(17))


@dataclass(frozen=True)
class Record:
    a0: F
    a1: F
    f0: F
    f1: F
    d0: F
    d1: F
    cap: F


def marked(z,s):
    p0,p1 = mass(z)
    h0,h1 = coupling(z)
    lo,hi = (s*h0,s*h1) if s else (6*h0,3290*h1)
    y0,y1 = sin_bounds(lo,hi)
    b0,b1 = sin_bounds(2*lo,2*hi)
    a0,a1 = p0*(z-1)*b0/2,p1*(z-1)*b1/2
    f0,f1 = (1+z)*a0*a0/(z*p1),(1+z)*a1*a1/(z*p0)
    d0,d1 = p0*(z-1)*ln(z,0)*y0**2, p1*(z-1)*ln(z,1)*y1**2
    assert 0<a0<=a1 and 0<d0<=d1 and 0<f0<=f1
    return Record(a0,a1,f0,f1,d0,d1,z*p1)


def budget(items,eps,weighted=False):
    # Item (record, rotation as a fraction of pi). Choose the weights
    # upwards, then price the resulting integer counts by direct substitution.
    k = [(x.cap/x.a0**2+1)*(t*PI[1])**2 for x,t in items]
    costs = [x.d1 if weighted else F(1) for x,t in items]
    weights = [root_upper(a*b) for a,b in zip(k,costs)]
    ns = [ceil(a*sum(weights)/(eps*b)) for a,b in zip(k,weights)]
    assert sum(a/n for a,n in zip(k,ns))<=eps
    return ns, sum(n*x.d1 for (x,t),n in zip(items,ns))


def main():
    inputs,prices,precision = [],[],[]
    for s in [6,140,3290,0]:
        for z in ([q,r,u,v,w] if s==140 else [q,v,w]):
            x = marked(z,s)
            inputs.append([s or 'interval',z,lower(x.a0,24),upper(x.a1,24),
                           lower(x.f0,26),upper(x.f1,26),lower(x.d0,26),upper(x.d1,26)])
        for alpha,beta in [(q,None),(v,w)]+([(r,u)] if s==140 else []):
            A = marked(alpha,s)
            B = marked(beta,s) if beta else None
            family = f'{alpha} and {beta}' if B else 'direct'
            items = ([(A,F(1,2)),(B,F(1,4)),(A,F(1,2))] if B
                     else [(A,F(1,4))])
            for eps in [F(1,10),F(1,100),F(1,1000)]:
                K=(1-2*eps)**2/(4*eps*(1-eps))
                nmin=ceil(K*sum(sqrt_lo(1/x.f1) for x in [A,B] if x)**2)
                dmin=K*sum(sqrt_lo(x.d0/x.f1) for x in [A,B] if x)**2
                ns,cost=budget(items,eps)
                cs,cheap=budget(items,eps,True)
                assert 0<dmin<=cheap<=cost+F('1e-10') and nmin<=sum(ns)
                if s==140:
                    precision.append([family,float(eps),nmin,sum(ns),lower(dmin,8),upper(cheap,8)])
                if eps!=F(1,100):
                    continue
                row=[s or 'interval',family,nmin,sum(ns),ns[0],ns[1] if B else 0,
                     lower(dmin,8),upper(cost,8),sum(cs),upper(cheap,8)]
                prices.append(row)
                print(*row)
            if B:
                # The simultaneous two-record transition only sees the joint cell.
                pair_cap = A.cap*B.cap
                count=ceil((pair_cap/(A.a0*B.a0)**2+1)*(PI[1]/4)**2*100)
                print('One pair per step, sufficient steps at 1%',count)
    write('records','s z a_low a_high fisher_low fisher_high debit_low debit_high',inputs)
    write('prices','s route n_lower n_sufficient n_first n_middle cost_lower cost_at_n cost_weighted_n cost_weighted',prices)
    write('precision','route delta n_lower n_sufficient cost_lower cost_sufficient',precision)


if __name__=='__main__':
    main()
