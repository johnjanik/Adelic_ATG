"""Refine the full doubling calibration on an interval using exact orbit masses."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import prod, isqrt, factorial, lcm
from functools import lru_cache
import csv
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'direction'))
from arithmetic import BASE, measure, fraction, coupling, joint, Q, SCALE, LCM, primitive

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

EXTRA=list(map(F,['3/2','4/3','5/3','6/5','5/4','8/5','7/4','8/7']))

def levels(mask):
    return [F(1),F(2)]+[x for j,x in enumerate(EXTRA) if (mask>>j)&1]

def masses():
    total=1<<len(EXTRA)
    weights=[]
    for m in range(total):
        targets=[joint(z) for z in levels(m)[2:]]
        def f(back,k):
            return prod(measure(i!=1,[q]+[t[i] for t in targets]+([1/q] if back else []))[k]
                        for i,q in enumerate(Q))
        lo=max(F(0),(f(False,0)-f(True,1))/BASE[1])
        hi=min(F(1),(f(False,1)-f(True,0))/BASE[0])
        weights.append((lo,hi))
    for j in range(len(EXTRA)):
        for m in range(total):
            if not m>>j&1:
                l,h=weights[m]
                ll,hh=weights[m|(1<<j)]
                weights[m]=max(F(0),l-hh),min(h,h-ll)
    assert all(l<=h for l,h in weights)
    assert sum(l for l,h in weights)<=1<=sum(h for l,h in weights)
    return weights



def ceilup(x,scale=10**15):
    return F(-(-x*scale//1),scale)


def root(x):
    return F(isqrt(x.numerator*SCALE**2//x.denominator)+1,SCALE)


def ledger():
    # Reuse the bounds proved in coherent-loading pp.15,20--22. The 1/42
    # term in its census for a>84, a/b>2 is replaced by a smaller estimate.
    arms=[measure(i!=1,[q]) for i,q in enumerate(Q)]
    f=[]
    for k in (3,4):
        a=sum(F(primitive(F(j+1,j),True)[0],SCALE*LCM[j]) for j in range(2,k))
        b=sum(F(1,j*(j+1)*LCM[j]) for j in range(2,k))
        f.append(a*b/(arms[0][1]*arms[1][1]))
    high=1-f[0]*(F(1,3)-F(1,14))-f[1]*(1-F(1,3))
    assert high<F('.268')
    # The forward/first overhead is at least 1. Each explicitly retained
    # marginal used to be a separate term in the finite union bound.
    removed=sum(fraction(x,False,False)[0] for x in EXTRA[2:])
    assert removed>F('.05808')
    bad=F('.1491')-(1-high)/42-removed
    assert bad<F('.0736')
    print('High-ratio second test < .268, removed marginal sum > .05808')
    print('Omitted probability below .0736')
    return F('.0736'),F('.01801'),F('.00263')


@lru_cache(None)
def model(m):
    R=levels(m)
    h=[[coupling(max(a/b,b/a)) if a!=b else (F(0),F(0))
        for a in R] for b in R]
    width=max(sum(x[1] for x in row) for row in h)
    first=max(sum(x[1]*abs(a-b) for x,b in zip(row,R)) for row,a in zip(h,R))
    return R,h,2*width*first


def sample(m,s):
    # Amplitudes computed with integer Taylor series. sG is rounded only
    # once, followed by a norm remainder and outward rounding of outputs.
    R,h,_=model(m)
    den=10**17
    A=[[int(s*l*den) for l,u in row] for row in h]
    assert max(s*u-F(z,den) for row,w in zip(h,A)
               for (l,u),z in zip(row,w))<F(1,10**13)
    n=len(R)
    degree=170
    width=F(max(map(sum,A)),den)
    assert width**(degree+1)/factorial(degree+1)<F(1,10**14)
    def row(j):
        f=[int(i==j) for i in range(n)]
        re=f.copy()
        im=[0]*n
        for k in range(1,degree+1):
            f=[sum(a*b for a,b in zip(t,f)) for t in A]
            r=1 if k%4<2 else -1
            re=[z*k*den+(r*x if k%2==0 else 0) for z,x in zip(re,f)]
            im=[z*k*den+(r*x if k%2 else 0) for z,x in zip(im,f)]
        return re,im
    a,b=row(0)
    c,d=row(1)
    D=lcm(*(x.denominator for x in R))
    scale=D*(den**degree*factorial(degree))**2
    tab=list(zip([int(x*D) for x in R],a,b,c,d))
    re=sum(x*(i*k+j*l) for x,i,j,k,l in tab)
    im=sum(x*(j*k-i*l) for x,i,j,k,l in tab)
    tr=sum(x*(i*i+j*j+k*k+l*l) for x,i,j,k,l in tab)
    # Duhamel error <= 10*1e-13 + 1e-14. The spectrum is in [1,2].
    err=F(1,10**10)
    def high(z):
        return F(-(-z*10**15//scale),10**15)
    return high(abs(re))+err,-high(-im)-err,high(tr)+err


def main():
    bad,up,down=ledger()
    prob=masses()
    cut=F(1,10000)
    use=[(m,F(l*10**15//1,10**15)) for m,(l,h) in enumerate(prob) if l>=cut]
    tiny=1-sum(p for _,p in use)
    assert tiny<F('.0011')
    print('Explicit classes',len(use),'remaining weight below .0011')
    curvature=ceilup(F(10,9)*sum(p*model(m)[2] for m,p in use))
    penalty=F(10,9)*bad+F(11,18)*up+down/2
    step=15
    interpolation=curvature*step**2/8
    print('Curvature, chord error and replacement charge upper',
          *(float(ceilup(z)) for z in [curvature,interpolation,penalty]))
    data=[]
    for s in range(2960,3291,step):
        re2=imag=tr=F(0)
        for m,p in use:
            r,i,t=sample(m,s)
            re2+=p*r*r
            imag+=p*i
            tr+=p*t
        phase=F('.0387')/2+root(F('.0774')*re2)
        margin=imag-tr/18-phase-penalty-F(13,18)*tiny-interpolation
        assert margin>0
        data.append([s,*[f'{float(z):.12f}' for z in [imag,tr,phase]],
                     f'{float(-ceilup(-margin,10**10)):.10f}'])
    assert data[-1][0]==3290 and len(data)==23
    print('Endpoint margins after interpolation',data[0][-1],data[-1][-1])
    print('Worst margin lower',min(x[-1] for x in data))
    with open('calibration.csv','w',newline='') as out:
        W=csv.writer(out,lineterminator='\n')
        W.writerow(['s','core_im','core_trace','phase_charge','margin_lower'])
        W.writerows(data)


if __name__=='__main__':
    main()
