"""Check localization bounds for an autonomous contact and a uniform current.

All spectral bounds are verified by integer or rational arithmetic. The finite
matrix checks and plots are diagnostics and use NumPy.
"""
import argparse
import csv
from fractions import Fraction as Q
from math import gcd, lcm, log, sqrt
from functools import lru_cache
from pathlib import Path
import numpy as np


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


def leading_minors(A):
    # Fraction-free symmetric elimination. Each pivot is a leading determinant.
    n=len(A)
    last=1
    out=[]
    for k in range(n):
        pivot=A[k][k]
        assert pivot>0
        out.append([k+1,pivot])
        for i in range(k+1,n):
            for j in range(i,n):
                a,b=divmod(pivot*A[i][j]-A[i][k]*A[k][j],last)
                assert not b
                A[i][j]=A[j][i]=a
        last=pivot
    save('minors','size determinant',out)


def matrix_bound(w):
    import json
    obj=json.loads(Path('matrix48.json').read_text())
    n=obj['size']
    assert obj['scale']==D and n==48 and len(obj['diag'])==n
    A=[[0]*n for i in range(n)]
    for (a,b),(l,h) in w.items():
        if a<=n:
            A[a-1][b-1]=A[b-1][a-1]=l
    for i,j,c in obj['redirect']:
        assert 1<=j<i<=n
        g=gcd(i,j)
        a,b=i//g,j//g
        A[i-1][j-1]+=c
        A[j-1][i-1]+=c
        A[a-1][b-1]-=c
        A[b-1][a-1]-=c
    for k,d in enumerate(obj['diag']):
        A[k][k]=d
    for (a,b),(l,h) in w.items():
        if a<=n:
            assert sum(A[z*a-1][z*b-1] for z in range(1,n//a+1))==l
    leading_minors(A)
    return Q(sum(obj['diag']),2*D)


def endpoints():
    w=weights(H)
    m=matrix_bound(w)
    assert Q(w[3,2][0],D)>Q('0.0112269')
    # A multiplicative sign gives a lower bound on the diameter. Any unit
    # phases work for a lower bound. No optimality of these signs is needed.
    signs=[1]*(H+1)
    for p in [3,5,13,17,19,29,31,37,43,53,59,71]:
        f=p
        while f<=H:
            for a in range(f,H+1,f):
                signs[a]*=-1
            f*=p
    for a in range(1,H+1):
        for b in range(1,H//a+1):
            assert signs[a*b]==signs[a]*signs[b]
    rows=[]
    hi=lo=sep=extra=count=0
    U=Q(S,V0)**3
    for a in range(2,H+1):
        for b in range(1,a):
            if gcd(a,b)>1:
                continue
            u,v=w[a,b]
            count+=1
            assert 0<=u<=v
            hi+=v
            lo+=u
            extra+=v if a>48 else v-u
            if signs[a]!=signs[b]:
                sep+=2*u
        tail=U/a**2
        if a<=12 or a in (16,24,32,48,64,96,128,192,H):
            rows.append([a,count,lo,hi,sep,float(tail),float(hi/D+tail)])
    save('heights','cutoff count floor_ticks ceil_ticks diameter_ticks tail norm_upper',rows)
    save('edges','a b floor_ticks ceil_ticks sign',[
        [a,b,u,v,signs[a]*signs[b]] for (a,b),(u,v) in w.items() if a<=48])
    lower=Q(sep,D)
    plus_lo=Q(lo,D)
    plus_hi=Q(hi,D)+tail
    minus_lo=-(m+Q(extra,D)+tail)
    minus_hi=plus_hi-lower
    upper=plus_hi-minus_lo
    print('Verified 48 positive leading minors. Dual bound %.12f.'%m)
    print('Ratios %d. Tail <= %.12g. Weight at 3/2 >= %.11g.'%(count,tail,Q(w[3,2][0],D)))
    print('Top %.12f to %.12f. Bottom %.12f to %.12f.'%(plus_lo,plus_hi,minus_lo,minus_hi))
    print('Spectral diameter %.12f to %.12f.'%(lower,upper))
    assert plus_hi < Q('0.0224') and lower>Q('0.03797') and upper<Q('0.03819')
    assert Q('0.02230')<plus_lo and plus_hi<Q('0.02238')
    save('spectrum','bound lower_num lower_den upper_num upper_den',[
        [name,i.numerator,i.denominator,j.numerator,j.denominator]
        for name,i,j in [('maximum',plus_lo,plus_hi),('minimum',minus_lo,minus_hi),('diameter',lower,upper)]])
    return rows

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


def paths(a,b,m):
    # Least integer n with (a/b)**n >= m**2. The float is a starting guess.
    from math import ceil
    n=max(1,ceil(2*log(m)/log(a/b)))
    while a**n < m*m*b**n:
        n+=1
    while n>1 and a**(n-1) >= m*m*b**(n-1):
        n-=1
    return n


@lru_cache(None)
def defect(n):
    # Last Taylor term is negative. The polynomial increases on [0,pi/2].
    p,r=314159,100000*(n+1)
    return (S*p*p*(12*r*r-p*p))//(24*r**4)


def filters(w):
    # The elementary pi bounds also follow from Machin's formula and the
    # alternating series for atan. Give exact enclosures for that calculation.
    def atan(d,k):
        return sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(k))
    pi0,pi1=Q('3.14159'),Q('3.14160')
    assert pi0<16*atan(5,10)-4*atan(239,9)
    assert pi1>16*atan(5,9)-4*atan(239,10)
    low=high=0
    for (a,b),(x,y) in w.items():
        l,h=log_ratio(a,b)
        low+=x*l*l
        high+=y*h*h
    A0=Q(low,2*D*S*S)
    A1=Q(high,2*D*S*S)+Q(S,V0)**3/H**2
    B0,B1=A0*pi0**2/4,A1*pi1**2/4
    assert Q('0.003529')<B0<B1<Q('0.003702')
    print('Log moment %.12g to %.12g. Asymptotic coefficient %.12g to %.12g.'%(A0,A1,B0,B1))
    z0,z1=psi_raw(1,1)
    # For j >= m, split at 2m and use that L_j is increasing in divisibility.
    def state_tail(m,Lm):
        return (Q(logbox(1,2)[1],Lm)+Q(S,2**(2*m-2)))/z0
    rows=[]
    printed={2: (3491,7705,'1'), 8: (605,857,'0.00117'), 16: (379,482,'1.14e-6'),
             32: (241,309,'5.32e-15'), 64: (178,215,'6.28e-28')}
    for m in (2,3,4,6,8,12,16,24,32,48,64,128,256):
        l,h=log_ratio(m,1)
        gap=sum(x*defect(paths(a,b,m)) for (a,b),(x,y) in w.items())
        gap=Q(gap,D*S)
        lm=lcm(*range(1,m+1))
        # The coarser geometric tail suffices on the third arm.
        lost=min(Q(1),state_tail(m,lm)+Q(S,V0*m*lm)+Q(S,z0*2**(m*m-2)))
        upper=B1*Q(S,l)**2
        main=Q(w[3,2][0]*defect(paths(3,2,m)),D*S)
        assert 0<main<=gap<upper
        rows.append([m,paths(3,2,m),float(main),float(gap),float(upper),
                     float(gap*Q(l,S)**2),float(B1),float(lost)])
        if m in printed:
            lo,hi,residue=printed[m]
            assert Q(lo,10**6)<gap<upper<Q(hi,10**6)
            assert lost<=Q(residue)
        if m in (2,32):
            print('m=%d. Gap > %.10g from 3/2 alone. Full lower %.10g. Excluded <= %.10g.'%(
                m,main,gap,lost))
        if m==2:
            assert paths(3,2,m)==4 and main>Q('0.00214')
        if m==32:
            assert paths(3,2,m)==18 and main>Q('0.00015') and lost<Q('6e-15')
    save('filters','m chain_3_2 gap_3_2 gap_lower gap_upper scaled_lower scaled_upper excluded_upper',rows)
    return rows


def reference():
    z0,z1=psi_raw(1,1)
    steps=[]
    total=qlo=qhi=Q(0)
    for a in range(2,65):
        for b in range(1,a):
            if gcd(a,b)>1:
                continue
            m,n=psi_raw(a,b)
            s,t=psi_raw(a*a,b*b)
            h,g=volume(a,b)
            factor=Q(b*(a+b),a*a)
            al=Q(m*s*h,z1*z1*V1)*factor
            ah=Q(n*t*g,z0*z0*V0)*factor
            x,y=weight(a,b)
            total+=ah
            qlo+=al*Q(x,2*D)**2
            qhi+=ah*Q(y,2*D)**2
        if a in (2,3,4,8,16,32,64):
            tail=2*Q(S,V0)**7/(7*a**7)
            steps.append([a,float(total),float(qlo),float(qhi),float(qhi+tail)])
    save('moments','height incident_sum_upper moment_lower moment_partial_upper moment_upper',steps)
    assert qlo>Q('5.106e-7') and qhi+tail<Q('5.107e-7')
    assert Q('0.0007145')**2<qlo and Q('0.0007147')**2>qhi+tail
    # Exclude the two state coordinates with w>8. For a>64 and b>=a/8
    # use the required divisors in all three legs to bound the union.
    outside=2*Q(psi_raw(1,1,8)[1],z0)
    c=Q(3*logbox(1,2)[1],z0)**2*Q(S,V0)
    large=c*(8+Q(64,7))/(2*64**2)
    assert total<Q('0.0302') and outside<Q('0.00047') and c<Q('7.7')
    assert total+outside+large<Q('0.05')
    # An exact two-point orbit. Bound zeta(2) by 100 terms and an integral.
    log2=Q(logbox(1,2)[0],S)
    log32=Q(logbox(2,3)[1],S)
    log43=Q(logbox(3,4)[0],S)
    zeta=sum(Q(1,k*k) for k in range(1,101))+Q(1,100)
    event=(log2/3-log32/6)*log43*Q(S**3,36*V1*z1*z1)/zeta
    assert event>Q('0.001405')
    assert 5*event/4>Q('0.00175')
    print('Incident sum < %.10f; omitted event <= %.10f. Central atom > %.10f.'%(
        total, outside+large,1-total-outside-large))
    print('Two-point event >= %.10f. Both satellite atoms >= %.10f.'%(event,5*event/4))
    print('Second moment %.12g to %.12g.'%(qlo,qhi+tail))
    return float(qlo),float(qhi+tail)


def contact():
    M=Q('0.0224')
    coupling=Q('0.00561')
    tol=Q('0.0028')
    rows=[]
    lengths={}
    for v in (Q(1),Q(1,2)):
        for k in (Q('0.00005'),1,4,8,10,11,12,40,100):
            r=2*k*M/v
            bound=coupling/(1+r)
            n=0
            if r<1:
                while M*r**(n+1)>tol:
                    n+=1
            else:
                n=-1
            rows.append([float(v),float(k),float(r),float(bound),n,float(M*r)])
            if k==8:
                assert bound>tol and n>=0
                lengths[v]=n+1
    assert lengths=={Q(1,2):7,Q(1):3}
    save('contact','vmin kappa r commutator_lower order free_error',rows)
    windows=[]
    for n in range(101):
        windows.append([n,max(0,n/2-2),n/2+lengths[Q(1,2)],n/2,lengths[1]])
    save('width','time lower upper main equal_rate_upper',windows)
    # A weak always-on perturbation and a fixed effect from the previous experiment.
    err=4*Q('0.00005')*M
    assert Q('9e-6')-err>Q('4.5e-6')
    print('Contact kappa=8: order 6 at error 0.0028. Test probability error <= %.7g.'%err)
    return windows


def boxes():
    # Finite exponent boxes for q=2,3,3/2 only. Compare spectral enclosure
    # to two test vectors with phases 1 and the sign chi(2)=1, chi(3)=-1.
    ratios=[(2,1,1,0),(3,1,0,1),(3,2,-1,1)]
    terms=[(i,j,sum(weight(a,b))/(4*D)) for a,b,i,j in ratios]
    total=sum(2*v for i,j,v in terms)
    rows=[]
    for n in (2,3,4,6,8,12,16,20):
        G=np.zeros((n*n,n*n))
        for i,j,v in terms:
            for a in range(n):
                for b in range(n):
                    if 0<=a+i<n and 0<=b+j<n:
                        u,z=a*n+b,(a+i)*n+b+j
                        G[u,z]=G[z,u]=v
        eig=np.linalg.eigvalsh(G)
        assert eig[-1]<total and eig[0]>-total
        vals=[]
        for s in (1,-1):
            vector=np.array([s**b/n for a in range(n) for b in range(n)])
            finite=sum(2*v*(s**j)*(n-abs(i))*(n-abs(j))/n**2 for i,j,v in terms)
            assert abs(vector@G@vector-finite)<2.e-14
            vals.append(finite)
        rows.append([n,eig[0],vals[1],vals[0],eig[-1],total])
    save('boxes','side minimum sign_test constant_test maximum norm_bound',rows)
    print('Checked %d finite prime exponent boxes with up to 400 states.'%len(rows))
    return rows


def profiles(moments):
    # Sine smear on a unit interval. The strain response is proportional
    # to the derivative of the autocorrelation.
    from scipy.optimize import brentq
    from scipy.special import roots_legendre
    pi=np.pi
    peak=brentq(lambda s: pi*(1-s)*np.cos(pi*s)-np.sin(pi*s),0,.5)
    h=(1-peak)*np.sin(pi*peak)
    def K(s):
        return (1-abs(s))*np.sin(pi*s)/h if abs(s)<1 else 0.
    assert abs(K(peak)-1)<1.e-12
    w,u=roots_legendre(64)
    for s in np.linspace(0.,1.,41):
        y=(1+w)*(1-s)/2
        val=-2*(1-s)/2*(u@(np.sin(pi*y)*np.cos(pi*(y+s))))/h
        assert abs(K(s)-val)<1.e-12
    q=sum(weight(3,2))/(4*D)
    z0,z1=psi_raw(1,1)
    V=(V0+V1)/(2*S)
    Z=(z0+z1)/(2*S)
    zeta=pi*pi/6
    zero=log(2)**2/(2*Z**2*V*zeta)
    part=(log(2)/3-log(1.5)/6)*log(4/3)/(36*V*Z**2*zeta)
    side=1.25*part
    times=[0,100,600]
    pulses=[]
    for x in np.linspace(-5.,5.,1001):
        vals=[zero*K(x)+side*(K(x-q*t)+K(x+q*t)) for t in times]
        pulses.append([x,*vals])
    save('pulse','offset t0 t100 t600',pulses)
    # Energy moments of the common shape under the full spectral law.
    y=(1+w)/2
    width=u@((y-.5)**2*np.cos(pi*y)**2)
    assert abs(width-(1/12+1/(2*pi*pi)))<1.e-12
    sigma=[]
    for t in range(0,5001,50):
        sigma.append([t,sqrt(width+t*t*moments[0]),sqrt(width+t*t*moments[1]),
                      t*.03797,t*.03819])
    save('energy','time sd_lower sd_upper spread_lower spread_upper',sigma)
    print('Component example. Inactive %.10f; isolated pair %.10f per sign.'%(zero,side))
    return pulses,sigma


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    heights=endpoints()
    filters(weights(H))
    moments=reference()
    windows=contact()
    grid=boxes()
    pulses,energy=profiles(moments)
    if args.plot:
        from figures import draw
        draw(heights,windows,grid,pulses,energy)
    print('All checks passed. The uniform comparison is a proposed dynamics.')
