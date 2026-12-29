"""Verify sector speeds and probabilities for the trace-weighted exchange.

The shell and log enclosures are adapted from the continuous study at a5ea45d.
All quantitative inequalities for the arithmetic model use integer or rational
checks. Pulse examples are separate numerical diagnostics.
"""
from collections import defaultdict
from itertools import product
from math import isqrt, prod, sqrt
import argparse
import csv
from fractions import Fraction as Q
from math import gcd, lcm
from functools import lru_cache

def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


J=48
H=256
S=10**20
D=10**14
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


def weight(a,b):
    x,y=volume(a,b)
    u,v=volume(a*a,b*b)
    # w=2 lambda
    return 2*x*x*u*D//V1**3,up(2*y*y*v*D,V0**3)


@lru_cache(None)
def weights(cap):
    return {(a,b):weight(a,b) for a in range(2,cap+1) for b in range(1,a) if gcd(a,b)==1}


@lru_cache(None)
def logbox(l,h):
    # log(h/l) = 2 atanh((h-l)/(h+l)), with ratio at most 1/3
    assert 0<l<=h<=2*l
    x,y=h-l,h+l
    a,b=x,y
    t=0
    for k in range(1,48,2):
        t+=2*S*a//(k*b)
        a*=x*x
        b*=y*y
    assert 18*S < 8*49*3**49
    return t,t+25


@lru_cache(None)
def psi_raw(a,b,start=1):
    low=high=0
    for j in range(max(start,a//b),J+1):
        for k in range(max(1,j*b//a),((j+1)*b-1)//a+1):
            l=max(j*b,k*a)
            h=min((j+1)*b,(k+1)*a)
            if l>=h:
                continue
            div=lcm(L[j],b*(L[k]//gcd(a,L[k])))
            u,v=logbox(l,h)
            low+=u//div
            high+=up(v,div)
    return low,high+up(S,2**(J-1))



def log_ratio(a,b):
    k=0
    while a>2*b:
        b*=2
        k+=1
    x,y=logbox(b,a)
    p,q=logbox(1,2)
    return x+k*p,y+k*q



Z0,Z1=psi_raw(1,1)


def pi_limits():
    def atan(d,k):
        return sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(k))
    return (16*atan(5,18)-4*atan(239,7),
            16*atan(5,19)-4*atan(239,8))


pi0,pi1=pi_limits()
DENS_LO=6/(Z1*pi1**2)
DENS_HI=6/(Z0*pi0**2)


def pd(A):
    # Strict positive definiteness by fraction-free leading determinants.
    den=1
    for i in range(len(A)):
        pivot=A[i][i]
        if pivot<=0:
            return False
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                a,r=divmod(A[j][k]*pivot-A[j][i]*A[i][k],den)
                assert r==0
                A[j][k]=a
        den=pivot
    return True


@lru_cache(None)
def edge(Sites):
    n=len(Sites)
    if n==1:
        return Q(0),Q(0)
    mat=[[0]*n for _ in Sites]
    err=[0]*n
    for i,a in enumerate(Sites):
        for j,b in enumerate(Sites[:i]):
            g=gcd(a,b)
            x,y=weight(a//g,b//g)
            mat[i][j]=mat[j][i]=x
            err[i]+=y-x
            err[j]+=y-x
    lo=0
    hi=max(map(sum,mat))+1
    while hi>lo+1:
        mid=(lo+hi)//2
        if pd([[mid if i==j else -v for j,v in enumerate(row)] for i,row in enumerate(mat)]):
            hi=mid
        else:
            lo=mid
    return Q(lo,2*D),Q(hi+max(err),2*D)


CAP=1024
LL=[1]
for i in range(1,CAP+1):
    LL.append(lcm(LL[-1],i))
primes=[a for a in range(2,CAP+1) if all(a%j for j in range(2,isqrt(a)+1))]


def patterns(n):
    tests=[]
    for k in range(1,isqrt(n)+1):
        j=n//(k*k)
        m=LL[j]//gcd(LL[j],k*k)
        if all(m%(p*p) for p in primes if p*p<=j):
            tests.append((k,m))
    ps=[p for p in primes if any(m%p==0 for _,m in tests)]
    den=prod(p+1 for p in ps)
    groups=defaultdict(int)
    for mask in product((0,1),repeat=len(ps)):
        u=prod(p for p,v in zip(ps,mask) if v)
        mass=prod(p for p,v in zip(ps,mask) if not v)
        sites=tuple(k for k,m in tests if u%m==0)
        groups[sites]+=mass
    assert sum(groups.values())==den
    return {k:Q(v,den) for k,v in groups.items()},len(ps)


def enumerate_shapes():
    aggregate=defaultdict(lambda:[Q(),Q()])
    sizes=defaultdict(lambda:[Q(),Q()])
    rows=[]
    cum0=cum1=Q()
    for n in range(1,CAP+1):
        l,h=logbox(n,n+1)
        cases,nt=patterns(n)
        mass=Q()
        for sites,w in cases.items():
            if not sites:
                continue
            assert len(sites)>=isqrt(n)-isqrt(n//2)
            g=gcd(*sites)
            S0=tuple(i//g for i in sites)
            v=w*sum(Q(1,k*k) for k in sites)
            mass+=v
            a,b=v*l*DENS_LO,v*h*DENS_HI
            cum0+=a
            cum1+=b
            for record in (aggregate[S0],sizes[len(sites)]):
                record[0]+=a
                record[1]+=b
        rows.append([n,nt,len(cases),float(mass*l*DENS_LO),float(cum0),float(cum1)])
    assert cum1<1 and Q(1025,1)*Q(2928,10000)**2>81
    assert Q(7072,10000)**2>Q(1,2)
    save('sieve','n relevant_primes patterns mass_floor cumulative_floor cumulative_ceil',rows)
    print('Through n=%d: %.12f to %.12f, %d templates, <=%d prime tests per n.'%(
        CAP,cum0,cum1,len(aggregate),max(r[1] for r in rows)))
    small=[k for k in aggregate if len(k)<=8]
    rows=[]
    for s in sorted(small,key=lambda s:(len(s),s)):
        a,b=aggregate[s]
        lo,hi=edge(s)
        rows.append([' '.join(map(str,s)),len(s),float(a),float(b),float(1+lo),float(1+hi)])
        if len(s)<=2:
            print('List',s,'mass %.12g to %.12g, speed %.12g to %.12g.'%(a,b,1+lo,1+hi))
    save('blocks','sites size probability_lo probability_hi speed_lo speed_hi',rows)
    sums=[]
    for j in range(1,9):
        part=[s for s in small if len(s)==j]
        a,b=sizes[j]
        low=min(edge(s)[0] for s in part)
        high=max(edge(s)[1] for s in part)
        sums.append([str(j),len(part),float(a),float(b),float(1+low),float(1+high)])
    left=1-sum(sizes[j][1] for j in range(1,9))
    right=1-sum(sizes[j][0] for j in range(1,9))
    sums.append(['9+','',float(left),float(right),'',''])
    save('by-size','size templates mass_lo mass_hi min_speed_floor max_speed_ceil',sums)
    print('All %d shapes with at most 8 sites. Other mass %.12f to %.12f.'%(len(small),left,right))
    assert len(small)==85 and Q('0.05180978')<left<right<Q('0.05180979')
    assert Q('0.68488354')<sizes[1][0]<sizes[1][1]<Q('0.68488355')
    assert max(edge(s)[1] for s in small)<Q('0.008811')
    return rows,sums,aggregate


def pairs(aggregate):
    rows=[]
    for a,b in [(2,1),(3,2),(4,3),(5,4),(6,5),(7,6)]:
        q=Q(a,b)
        lp,hp=aggregate[(b,a)]
        lc,hc=edge((b,a))
        t0,t1=volume(a,b)
        m0,m1=psi_raw(a,b)
        mix=(1+q)/(2*(1+q*q))
        lo=Q(t0*m0,V1*Z1)*mix
        hi=Q(t1*m1,V0*Z0)*mix
        assert 0<lo<=hi<Q(1,2)
        if (a,b)==(2,1):
            assert Q('0.000989')**2<lp*lo**2<hp*hi**2<Q('0.000991')**2
            assert Q('1.00024882')<1+lc<1+hc<Q('1.00024883')
        if (a,b)==(3,2):
            assert Q('0.01323')**2<lp*lo**2<hp*hi**2<Q('0.01324')**2
            assert Q('1.00561345')<1+lc<1+hc<Q('1.00561347')
        if (a,b) in [(2,1),(3,2)]:
            print('q=%s: top mass %.12g, original receiver peak %.12g.'%(q,lo,float(lo)*sqrt(lp)))
        rows.append([str(q),float(lp),float(hp),float(lc),float(hc),float(lo),float(hi),
                     sqrt(lp)*float(lo)])
    save('pairs','ratio list_lo list_hi excess_lo excess_hi atom_lo atom_hi peak_estimate',rows)
    return rows


def height_cost():
    rows=[]
    for j in range(3,21):
        h=2**j
        k=2*j
        m=isqrt(h*h//k)
        assert m*m*k<=h*h and (m+1)**2*k>h*h
        upper=Q(S,Z0*2**(k-2))+Q(log_ratio(k,1)[1]*6,Z0*m)/(pi0**2)
        # m <= h/sqrt(k), discarded denominators are strictly greater than m.
        rows.append([h,k,m,float(min(upper,1)),float(sqrt(min(upper,1)))])
    save('precision','height split denominator_floor probability_upper vector_error_upper',rows)
    return rows


def coefficient():
    lo=hi=0
    rows=[]
    for (a,b),(x,y) in weights(H).items():
        l,h=log_ratio(a,b)
        lo+=x*l*l
        hi+=y*h*h
        if b==a-1 and (a<=8 or a in (12,16,24,32,48,64,96,128,192,256)):
            A=Q(lo,2*D*S*S)
            B=Q(hi,2*D*S*S)+Q(S,V0)**3/a**2
            b0,b1=A*pi0**2/4,B*pi1**2/4
            rows.append([a,float(A),float(B),float(b0),float(b1),4*sqrt(b0),4*sqrt(b1)])
    assert Q('0.003529')<b0<b1<Q('0.003702')
    assert Q('0.2376')**2<16*b0<16*b1<Q('0.2434')**2
    print('B %.12g to %.12g, tail coefficient %.12g to %.12g.'%(b0,b1,4*sqrt(b0),4*sqrt(b1)))
    save('coefficient','height moment_lo moment_hi B_lo B_hi constant_lo constant_hi',rows)
    return rows


def verify_small_graphs():
    # Compute all labels using the original arrow definition independently.
    # For y=d^2 u take a squarefree positive integer u. Checking q=a/b up to
    # sqrt(n) in each index suffices because a divides d and d*b/a<=sqrt(n).
    checked=0
    for n in range(1,100):
        for u in (1,2,3,5,6,7,10,14,15,21,30,210):
            sites=[k for k in range(1,isqrt(n)+1) if not k*k*u%LL[n//(k*k)]]
            for d in sites:
                x=Q(2*d*d,2*n+1)
                y=d*d*u
                found=[]
                for a in range(1,isqrt(n)+1):
                    for b in range(1,isqrt(n)+1):
                        if gcd(a,b)>1:
                            continue
                        z=x*Q(b*b,a*a)
                        if z<=1 and y*b*b%(a*a)==0 and y*b*b%(a*a*LL[int(1/z)])==0:
                            found.append(Q(a,b))
                assert sorted(found)==sorted(Q(d,k) for k in sites)
                checked+=1
    print('Checked %d rooted orbits by direct membership.'%checked)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    shapes,sizes,measure=enumerate_shapes()
    pair_data=pairs(measure)
    estimates=height_cost()
    constants=coefficient()
    verify_small_graphs()
    if args.plot:
        from figures import draw
        draw(shapes,sizes,pair_data,estimates,constants)
    print('Verified. The calculations assume the common velocity operator.')
