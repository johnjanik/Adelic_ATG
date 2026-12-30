"""Directed bounds for the strength, variance and incidence of the full exchange."""
import csv
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'local-flip'))
from source import ln, PI, isolated, q
from arithmetic import V, Z, SCALE, show, measure, over, coupling

if not __debug__:
    raise SystemExit("Keep Python assertions enabled.")

M=F(224,10000)


def write(name,fields,rows):
    with open(name+'.csv','w',newline='',encoding='utf8') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(fields.split())
        out.writerows(rows)


def root_up(x):
    return F(isqrt(x.numerator*SCALE**2//x.denominator)+1,SCALE)


def bounds(x):
    t=x*SCALE
    return F(t.__floor__(),SCALE), F(t.__ceil__(),SCALE)


def stats(N=64,K=10):
    # Both orientations share one trace domain. The other arms have density 1/x.
    var=[F(0),F(0)]
    mass=F(0)
    rows=[]
    for a in range(2,N+1):
        for b in range(1,a):
            if gcd(a,b)>1:
                continue
            r=F(a,b)
            lam=coupling(r)
            mu=over(measure(True,[r]),Z)
            nu=over(measure(True,[r*r]),Z)
            h=over(measure(False,[r]),V)
            incidence=[mu[i]*h[i]*nu[i]*(1+r)/r**2 for i in (0,1)]
            mass+=bounds(incidence[1])[1]
            for i in (0,1):
                var[i]+=bounds(lam[i]**2*incidence[i])[i]
            if a<=12 or r==q:
                rows.append([str(r),*show(lam),*show(incidence),
                            *show(tuple(lam[i]**2*incidence[i] for i in (0,1)),22)])
        measure_cache()
    write('weights','ratio coupling_low coupling_high incident_low incident_high variance_low variance_high',rows)
    # Incidence in either direction is bounded by 1/(V*a). Two directions.
    var[1]+=F(2,7*N**7)/V[0]**7
    logk=ln(K,1)
    omitted=(2*F(4,K*2**K)/Z[0]+logk**2/(Z[0]**2*V[0])
             *(logk+K+F(K+K*K,N))/(2*N**2))
    assert mass+omitted<F('.05')
    print('Partial incidence upper',show((0*mass,mass))[1])
    print('Omitted incidence upper',show((0*mass,omitted))[1])
    print('Isolated mass lower',show((1-mass-omitted,F(1)))[0])
    print('Full variance',*show(var,19))
    for r in ('3/2','21/20'):
        row=next(row for row in rows if row[0]==r)
        fraction=F(row[-2])/var[1],F(row[-1])/var[0]
        print('Fraction of launch variance',r,*show(fraction,14))
    return tuple(var)


def measure_cache():
    # Drop cached domains, not the fixed volume bounds.
    from arithmetic import integral
    integral.cache_clear()


def strength():
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conserved'))
    from check_conserved import weight, D
    N=256
    total=sum(weight(a,b)[1] for a in range(2,N+1) for b in range(1,a) if gcd(a,b)==1)
    upper=F(total,D)+1/(V[0]**3*N**2)
    print('Full norm upper',show((F(0),upper))[1])
    assert upper<M


def prices(var):
    # Common speed and the optional homogeneous spread. Length one, d=2.
    rows=[]
    for lo,hi in [(F(1),F(1)),(1-M,1+M)]:
        for k in map(F,['.01','.1','1','10','100']):
            d=2
            width=1+d*hi
            energy=min(k*M,(2*k*k*d+k**3*d*d*M)*var[1])/lo
            S=2*PI[1]*width*energy
            td=min(F(1),root_up(S/2),d*k*root_up(var[1]))
            rows.append([str(lo),str(k),*[show((F(0),x),15)[1] for x in (energy,S,td)]])
            if k==1:
                print('Unit coupling, minimum speed',str(lo),'upper bounds E S contrast',*rows[-1][2:])
    write('costs','speed_lower coupling energy_upper entropy_upper contrast_upper',rows)


def two_level():
    p=tuple(isolated(i) for i in (0,1))
    lam=coupling(q)
    x,y=6*lam[0],3290*lam[1]
    assert 0<x<y<F(1,10)
    print('Lower source probability',*show(p,21))
    print('Pair probability',*show(tuple((1+q)*x for x in p),21))
    print('Conditional raw upward transfer',*show(((x-x**3/6)**2,y*y),16))
    print('Modular upward transfer maximum upper',show((F(0),4*y*y),16)[1])
    print('Maximum conditional pulse versus idle upper',show((F(0),y/41),16)[1])
    assert 4*y*y<F('.001061')


if __name__=='__main__':
    strength()
    prices(stats())
    two_level()
