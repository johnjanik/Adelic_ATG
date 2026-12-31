"""Reproduce the reciprocal-contact tests. Run in this directory with python3 -B."""
import csv
import math
import sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

# Reuse the arithmetic window enclosures from the first propagation study.
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'fronts'))
import check_fronts as old


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def save(stem, header, rows):
    with open(stem+'.csv','w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def shape(x, n=11):
    return format(float(x),'.%de'%n)


def outward(x, lower):
    # Decimal rational endpoints with 10 significant digits, rounded outward.
    e=math.floor(math.log10(float(x)))
    d=Q(10)**(9-e)
    y=math.floor(x*d) if lower else math.ceil(x*d)
    return f'{y//10**9}.{y%10**9:09d}e{e:+d}'


def mul(*intervals):
    return tuple(math.prod(q[i] for q in intervals) for i in [0,1])


def scale(I,c):
    return mul(I,(c,c))


@lru_cache(None)
def source(*marks):
    """Positive-ratio common source, integrated on the entire original Haar window."""
    marks=sorted(set([Q(1),*marks]))
    require(marks[0]==1 and marks[-1]<old.N+1,'window of the example')
    cap=old.N+1
    cuts={Q(cap)}
    for r in marks:
        cuts.update(r*j for j in range(math.ceil(marks[-1]/r),math.ceil(cap/r)))
    edges=sorted(cuts)
    low=high=0
    for lo,hi in zip(edges,edges[1:]):
        factors=[]
        for r in marks:
            L=old.lc[lo//r]
            factors.append(r.denominator*(L//math.gcd(r.numerator,L)))
        div=math.lcm(*factors)
        z=hi/lo
        a,b=old.log_box(z.denominator,z.numerator)
        low+=a//div
        high+=old.up(b,div)
    # The omitted tail is at most 2^(1-N) by the earlier lcm estimate.
    tail=old.up(old.D,2**(old.N-1))
    return Q(low,old.D)/old.Z[1], Q(high+tail,old.D)/old.Z[0]


def response(t):
    h=old.mass(t)[0]
    lam=mul(h,h,old.mass(t*t)[0])
    M=source(t,t*t,t**3,Q(2),Q(3))
    p=scale(mul(M,M),1/t**3)
    C=scale(mul(lam,lam,h,p),(t-1)**2/t)
    require(0<C[0]<=C[1] and C[1]/C[0]<1+Q(1,10**10),'response enclosure')
    return h,lam,M,p,C


def window_test():
    rows=[]
    for t in [Q(3,2),Q(4,3),Q(5,4),Q(6,5),Q(2),Q(9,4),Q(16,9),Q(25,16)]:
        # Compare the partition with the independent one- and two-label code.
        a,b=source(t,t*t)
        c,d=old.mass(t,t*t)[1]
        require(a<=d and c<=b,'two-label cross-check')
        h,lam,M,p,C=response(t)
        rows.append([str(t),str(t**3),*[shape(sum(I)/2) for I in (h,lam,M,p)],
                     outward(C[0],True),outward(C[1],False)])
    save('contact','t total h lambda common_mass pair_mass lower upper',rows)
    print('Eight positive responses. Independent two-label shell comparisons passed.')
    for r in (rows[0],rows[6]):
        print('t='+r[0]+': '+r[-2]+' < coefficient < '+r[-1])


def norm_bound():
    # Positive finite sum plus the analytic rational-height tail from Fronts, pp. 2 and 7.
    bound=Q()
    for a in range(2,33):
        for b in range(1,a):
            if math.gcd(a,b)==1:
                t=Q(a,b)
                bound+=2*old.mass(t)[0][1]**2*old.mass(t*t)[0][1]
    bound+=1/(old.V[0]**3*32**2)
    require(bound<Q(27,1000),'infinite contact')
    print('Arithmetic norm bound < '+outward(bound,False))


def estimator(m):
    # Weights differentiate at zero in s^2, using that the constant term vanishes.
    u=[Q(8*j,m)**2 for j in range(1,m+1)]
    w=[math.prod(v/(v-x) for v in u if v!=x)/x for x in u]
    for k in range(1,m+1):
        require(sum(a*x**k for a,x in zip(w,u))==int(k==1),'polynomial exactness')
    # ||H|| <= .054. The even Taylor series uses ||ad H|| <= .108.
    n=2*m+2
    z=Q(108,1000)**2
    tail=sum(abs(a)*(x*z)**(m+1)/math.factorial(n)/(1-x*z/((n+1)*(n+2)))
             for a,x in zip(w,u))
    return w,tail


def interpolation():
    rows=[]
    for m in range(3,14):
        w,tail=estimator(m)
        norm=sum(map(abs,w))
        rows.append([m,shape(norm),outward(tail,False)]+[
            shape(max(Q(0),(response(t)[-1][0]-tail)/norm))
            for t in [Q(3,2),Q(16,9)]])
    save('sampling','settings weight_norm tail_upper main_bias square_bias',rows)
    for m,t in [(6,Q(3,2)),(12,Q(16,9))]:
        w,tail=estimator(m)
        gain=(response(t)[-1][0]-tail)/sum(map(abs,w))
        require(gain>0,'finite witness')
        print(f'{m} settings for t={t}: weighted correlation > '+outward(gain,True))
    save('weights','settings pulse coefficient',
         [(m,str(Q(8*j,m)),str(a)) for m in (6,12) for j,a in enumerate(estimator(m)[0],1)])

if __name__=='__main__':
    window_test()
    norm_bound()
    interpolation()
