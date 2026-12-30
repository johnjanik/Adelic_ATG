"""Finite checks for modular energy and two-pass routing. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import sinh, expm1, gcd, lcm, log, pi, sqrt, exp, sin, cos

import numpy as np
from scipy.linalg import expm
from scipy.special import i0e, i1e
from scipy.integrate import quad


# Integer volume and logarithm enclosures adapted from the continuous and calibrated-state studies.
def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


J=48
S=10**24
D=10**21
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


@lru_cache(16384)
def weight(a,b):
    x,y=volume(a,b)
    u,v=volume(a*a,b*b)
    # w=2 lambda
    return 2*x*x*u*D//V1**3,up(2*y*y*v*D,V0**3)


def logbox(l,h):
    g=gcd(l,h)
    return short_log(l//g,h//g)


@lru_cache(200000)
def short_log(l,h):
    # log(h/l) = 2 atanh((h-l)/(h+l)), with ratio at most 1/3
    assert 0<l<=h<=2*l
    x,y=h-l,h+l
    s=gcd(x,y)
    x,y=x//s,y//s
    a,b=x,y
    t=0
    for k in range(1,60,2):
        t+=2*S*a//(k*b)
        a*=x*x
        b*=y*y
    assert 18*S < 8*61*3**61
    return t,t+31


@lru_cache(16384)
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


def arithmetic():
    lam = sum(weight(3,2))/(4*D)
    normal = sum(psi_raw(1,1))/(2*S)
    V = (V0+V1)/(2*S)
    p = log(1.5)/(2*normal)
    h = 1/(12*V)
    f0 = sum(log(1+1/j)/L[j] for j in range(4,9))/normal
    delta = p*h*f0/4
    assert .0056134598 < lam < .0056134600
    assert .00018430672121 < delta < .00018430672122
    return lam,delta


def seed(order,panels):
    # Fourier transform of sin^4(pi*x) on [0,1]. No endpoints in quadrature.
    x,w=np.polynomial.legendre.leggauss(order)
    k=pi*(2*np.arange(panels)[:,None]+1+x)
    y=k/(2*pi)
    power=(3*np.sin(k/2)/(k*(y*y-1)*(y*y-4)))**2
    I=np.array([(pi*w*power*k**(j+1)).sum() for j in range(4)])
    a=sqrt(I[0]/I[2])
    N=.5*(sqrt(I[0]*I[2])/I[1]-1)
    kappa=(2*N+1)*(I[1]+a*a*I[3])/(4*a*I[1])-I[2]/(2*I[1])
    assert abs(I[1]-5*pi**3/8)<1.e-10
    # Parseval on f'' with squared norm 4*pi^4.
    assert abs(I[3]-4*pi**5)<1.e-7
    return np.r_[I,a,N,kappa]


def logarithm(a,b):
    """Enclose log(a/b) with a >= b in units 1/S by removing twos."""
    k=0
    while a>2*b:
        k+=1
        b*=2
    return [t+k*z for t,z in zip(logbox(b,a),logbox(1,2))]


def char(n):
    s=1
    for p in (2,3):
        while n%p==0:
            n//=p
            s=-s
    return s


def information():
    """Sum full and odd components, with a common upper bound on both tails."""
    z0,z1=psi_raw(1,1)
    scale=10**30
    bounds=[0,0,0,0]
    rows=[]
    count=0
    for a in range(2,257):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            count+=1
            v=volume(a,b)
            w=volume(a*a,b*b)
            x=psi_raw(a,b)
            y=psi_raw(a*a,b*b)
            logs=logarithm(a,b)
            for i,(V,Z) in enumerate(((V1,z1),(V0,z0))):
                numer=2*v[i]**5*w[i]**2*x[i]*y[i]*b*(a-b)*logs[i]*scale
                denom=V**7*Z**2*a*a*S
                term=up(numer,denom) if i else numer//denom
                bounds[i]+=term
                if char(a)*char(b)<0:
                    bounds[2+i]+=term
        if a in (2,3,4,8,16,32,64,128,256):
            tail=(Q(logarithm(a,1)[1],S)+Q(1,7))*Q(S,V0)**7/(14*a**7)
            rows.append([a,count,*bounds,up(scale*tail.numerator,tail.denominator)])
    assert count==19947
    save('curvature','height count all_low all_high odd_low odd_high tail_high',rows)
    low,hi,odd,odd_hi=[Q(k,scale) for k in bounds]
    hi+=tail
    odd_hi+=tail
    assert Q('8.13012702e-8')<low<hi<Q('8.13012706e-8')
    assert 0<odd<odd_hi<low
    print(f'Entropy curvature {float(low):.11g} to {float(hi):.11g}')
    print(f'Odd curvature {float(odd):.11g} to {float(odd_hi):.11g}')
    print(f'Odd fraction {float(odd/hi):.10g} to {float(odd_hi/low):.10g}')
    return float((low+hi)/2),float(odd_hi/low)


def clock(q,n):
    z,w=np.polynomial.legendre.leggauss(n)
    d=log((q+1)/q)
    v=d*(1+z)/2
    u=v[:,None]
    prob=w[:,None]*w*np.exp(v)*q*d/4
    assert abs(prob.sum()-1)<1.e-12
    return u,u-v,prob


def coeff(n):
    k=log(2)
    d=log(1.5)
    lam,delta=arithmetic()
    lam2=sum(weight(2,1))/(4*D)
    lam4=sum(weight(4,1))/(4*D)
    p=3*delta
    N=seed(48,256)[5]
    u,r,law=clock(2,n)
    w=np.exp(u-d)
    d2=p*(law*w*w).sum()
    assert abs(d2-p*5/(18*d))<1.e-16
    assert abs((w*law*np.sin(k*r)).sum())<2.e-15
    beta=2*lam2*p*(w*law*np.cos(k*r)).sum()/(3*sqrt(d2))
    V=(V0+V1)/(2*S)
    Z=sum(psi_raw(1,1))/(2*S)
    a=log(1.25)/(12*Z)
    t=1/(20*12*V)
    u4,r4,prob4=clock(4,n)
    p4=5*a*t*sum(log(1+1/i)/L[i] for i in range(16,25))/(16*Z)
    dx4=(12/5)*lam4*(prob4*np.sin(2*k*r4)).sum()
    vals=[p,p4,lam2,lam4,d2,beta,dx4]
    for angle in (lam*np.sin(r*d),16*lam**5*np.sin(r*d)**3):
        f=exp(-(1+2*N)/8)*np.sin(np.sin(angle))
        loss=2*np.sin(angle/2)**2
        j=2*N*(1+N)*loss
        one_minus_c=-np.expm1(-np.log1p(j)-(1+2*N)*loss/(1+j))
        debit=(law*one_minus_c).sum()*k/6
        signed=delta*lam2*(law*np.sin(r*k)*f**2).sum()
        harmonic=-p**2*p4*dx4*(law*f**2).sum()/12
        assert debit>0 and signed<0 and harmonic>0
        vals.extend([debit,signed,harmonic])
    return np.array(vals)


def coefficients():
    a=coeff(48)
    assert np.max(abs(a/coeff(24)-1))<1.e-10
    names='p_active p_four lambda_two lambda_four d2 beta dx_four debit_1 slope_1 harmonic_1 debit_5 slope_5 harmonic_5'
    for name,value in zip(names.split(),a):
        print(f'{name:14s} {value:.10g}')
    assert abs(a[8]/(-1.1057037e-16)-1)<1.e-7
    return a[5]


I=np.eye(2)
X=I[::-1]
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
P=(I+Z)/2
Q1=I-P
V=(X-1j*Y)/2
gamma=(I-Z/3)/2
CZ=np.diag([1.,1.,1.,-1.])
swap=np.eye(4)[[0,2,1,3]]


def kron(*args):
    a=args[0]
    for b in args[1:]:
        a=np.kron(a,b)
    return a


def adj(A):
    return A.conj().T


def act(U,r):
    return U@r@adj(U)


def check(a,b,tol=4.e-12):
    np.testing.assert_allclose(a,b,atol=tol,rtol=0.)


def tr(a):
    return np.trace(a).real


def charge(n):
    return np.diag([n-i.bit_count() for i in range(2**n)])


def rotation(phi):
    return np.asarray([[cos(phi),-sin(phi)],[sin(phi),cos(phi)]])


def routing():
    xs=kron(X,I)
    zs=kron(Z,I)
    xr=kron(I,X)
    base=kron(gamma,I/2)
    K=log(2)*kron(P,I)
    route=kron(X,Y)
    rng=np.random.default_rng(652)
    def measure(U):
        d=tr(zs@act(U,zs))/4
        v=tr(xr@act(adj(U),xs))/4
        w=tr(K@(act(U,base)-base))
        check(w,log(2)*(1-d)/6)
        assert v*v+d*d<=1+1.e-13
        return v,w
    for j in range(512):
        a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        U=np.linalg.qr(a)[0]
        measure(U)
    check(measure(swap),[1,log(2)/6])
    rows=[]
    phi=.53
    c=cos(phi)
    turn=rotation(phi)
    idle=kron(P,P)
    gamma1=(I+.32*X+.24*Y-.23*Z)/2
    C=kron(P,I)+kron(Q1,X)
    read=kron(np.eye(4),X,X)
    E=kron(K,np.eye(4))
    for j in range(33):
        theta=j*pi/64
        L=CZ@expm(.5j*theta*route)
        v,w=measure(L)
        check(v,sin(theta))
        check(w,(1-cos(theta))*log(2)/6)
        steps=[0,1-c,1-c*cos(theta),1-c*c*cos(theta),
               1-c*(c+(1-c)*v**2)]
        rows.append([j,v,w,*(e*log(2)/6 for e in steps[1:])])
        for h in (-1,1):
            sel=(np.eye(4)-h*xs)/2
            w1=np.eye(16)+kron(sel,turn-I,I)
            w2=np.eye(16)+kron(sel,I,turn-I)
            gates=[kron(C,np.eye(4)),w1,kron(L,np.eye(4)),w2,
                   kron(C@adj(L),np.eye(4))]
            ref=tr(K@base)
            state=kron(base,idle)
            probe=kron(gamma1,I/2,idle)
            for gate,cost in zip(gates,steps):
                state=act(gate,state)
                probe=act(gate,probe)
                check(tr(state@E)-ref,log(2)/6*cost)
            check(tr(read@probe),sin(2*phi)**2*(1+.32*v)/4)
    save('ledger','angle_pi_over_64 visibility baseline_cost first outward second returned',rows)
    print('512 general unitaries, 33 sharp costs and 66 coherent two-pass circuits passed')


def harmonics():
    # S, A, B of respective gaps 1, 1, 2 in units of log 2.
    K=kron(P,I,I)+kron(I,P,I)+2*kron(I,I,P)
    A=kron(V,V,adj(V))
    b=(I-.6*Z)/2
    for theta in np.linspace(-pi,pi,11):
        U=expm(theta*(A-adj(A)))
        check(act(U,K),K)
        check(act(U,kron(gamma,gamma,b)),kron(gamma,gamma,b))
        read=kron(X,X,I)
        for state,slope in [(kron(gamma,gamma,X/2),-sin(theta)/3),
                            (kron(X/2,gamma,b),0),(kron(gamma,X/2,b),0)]:
            check(tr(read@act(U,state)),slope)
    # S, R, B with a tracial R.
    ZZ=kron(P,I,I)+kron(I,I,P)
    F=kron(I,(I+X)/2,I)+kron(I,(I-X)/2,Z)
    swapSB=np.eye(8).reshape(2,2,2,8).swapaxes(0,2).reshape(8,8)
    L=swapSB@F
    check(act(L,ZZ),ZZ)
    check(act(adj(L),kron(X,I,I)),kron(I,X,X))
    print('Matched-gap supplier and 11 three-record resonant rotations passed')


def collect():
    # Tensor order S, R, spares. Test each exact operator identity before averaging.
    op=[kron(X,Z),kron(Y,Z),kron(I,X),kron(Z,X)]
    U=expm(.413j*(kron(X,Y,X)+kron(Y,Y,Y))/2)
    for x,y,z in ((.21,-.12,-.4),(-.32,.21,.76),(.3,.7,.03)):
        s=(I+x*X+y*Y+z*Z)/2
        c,l=cos(.413),sin(.413)
        mat=[[c,0,l*x,0],[0,c,l*y,0],[-c*l*x,-c*l*y,c*c,l*l*z],[0,0,0,1]]
        for a,b in zip(op,mat):
            raw=act(adj(U),kron(a,I)).reshape(4,2,4,2)
            check(np.einsum('ajbk,kj->ab',raw,s),sum(t*q for t,q in zip(op,b)))
    for n in range(1,6):
        d=2**n
        eye=np.eye(d)
        H=np.zeros((4*d,4*d),complex)
        weights=np.linspace(.68,.97,n)
        rho=np.eye(1)
        mat=np.eye(3)
        t=.7
        for j,w in enumerate(weights):
            def at(a):
                return kron(np.eye(2**j),a,np.eye(2**(n-j-1)))
            Hj=w*(kron(X,Y,at(X))+kron(Y,Y,at(Y)))/(2*sqrt(n))
            H+=Hj
            c,l=cos(t*w/sqrt(n)),sin(t*w/sqrt(n))
            x,y=.25,.07
            rho=kron(rho,(I+x*X+y*Y-.1*Z)/2)
            mat=mat@np.array([[c,0,-c*l*x],[0,c,-c*l*y],[l*x,l*y,c*c]])
            if j==0:
                seq=np.eye(4*d)
            seq=expm(1j*t*Hj)@seq
        full=act(adj(seq),kron(op[0],eye))
        check(tr(kron(op[2]/4,rho)@full),mat[2,0])
        phase=np.diag([(-1)**(r*(s+b.bit_count())+b.bit_count()*(b.bit_count()+1)//2)
                       for s in (0,1) for r in (0,1) for b in range(d)])
        check(phase@H,H@phase)
        check(act(phase,kron(X,I,eye)),kron(X,Z,eye))
        K=kron(P,I,eye)+kron(I,I,charge(n))
        B=pi*(np.eye(4*d)-phase)/2+t*H
        check(K@B,B@K)
        check(expm(1j*B),phase@expm(1j*t*H))
        target=pi/(2*t)*kron(X,Y,eye)/2
        v=tr(kron(op[2]/4,rho)@act(expm(-1j*t*H),kron(op[0],eye)))
        bound=2*t*t*tr(kron(I/2,I/2,rho)@(H-target)@(H-target))
        assert 1-v<=bound+1.e-12
    print('One-step channel, finite products and collective Hamiltonians through five spares passed')


def paired_contact():
    """Project a direction statistic onto exactly one modular frequency."""
    for n in (2,4,6):
        d=2**n
        eye=np.eye(d)
        def at(A,j):
            return kron(np.eye(2**j),A,np.eye(2**(n-1-j)))
        a=sum(at(X,j) for j in range(n//2))
        b=sum(at(Y,j) for j in range(n//2,n))
        check(a@b,b@a)
        vals,vectors=np.linalg.eigh(a@a+b@b)
        F0=(a-1j*b)@act(vectors,np.diag([x**(-.5) if x>1.e-9 else 0 for x in vals]))
        ch=charge(n)
        freq=np.diag(ch)[None,:]-np.diag(ch)[:,None]
        F=sum(F0*np.exp(2j*pi*m*(freq-1)/(2*n+1)) for m in range(2*n+1))/(2*n+1)
        check(F,F0*(freq==1))
        F=F0*(freq==1)
        # Work in the exact charge blocks. Degenerate singular vectors can otherwise
        # mix charges, magnifying roundoff near the endpoint of arccos.
        partial=[np.zeros_like(F) for _ in range(2)]
        for j in range(n):
            block=np.ix_(np.diag(ch)==j,np.diag(ch)==j+1)
            a0,s,b0=np.linalg.svd(F[block],full_matrices=False)
            assert s[0]<=1+1.e-12
            mask=s>1.e-10
            for mat,h in zip(partial,(-1,1)):
                mat[block]=(a0[:,mask]*np.exp(h*1j*np.arccos(s[mask].clip(0,1))))@b0[mask,:]
        check(sum(partial)/2,F)
        for U in partial:
            L=kron(V,adj(U))
            check(L@adj(L)@L,L)
            check(kron(P,eye)@L+kron(I,ch)@L,L@(kron(P,eye)+kron(I,ch)))
            if n==2:
                path(U)
    print('Fourier projections at 2, 4 and 6 spares, polar settings and 12 path evolutions and four relative modular clocks passed')


def path(U):
    # Order S, spares, R, probe 1, probe 2. Compute a full unitary evolution.
    d=len(U)
    A=kron(V,adj(U))
    row=A@adj(A)
    col=adj(A)@A
    T=row+col
    Id=np.eye(2*d)
    C=kron(Id-row,I)+kron(row,X)
    S=kron(Id-T,I)+kron(col,P)+kron(row,Q1)+kron(A,adj(V))+kron(adj(A),V)
    check(S@S,np.eye(4*d))
    C=kron(C,I,I)
    S=kron(S,I,I)
    K=kron(P,np.eye(d),I,I,I)+kron(I,charge(2),I,I,I)
    r=(I+.7*X-.35*Z)/2
    inp=kron((I+.38*X+.11*Y-.26*Z)/2,r,r)
    state=kron(inp,I/2,P,P)
    phi=.51
    obs=kron(Id,I,X,X)
    ident=np.eye(16*d)
    expected=sin(2*phi)**2*tr(inp@(T+A+adj(A)))/4
    hop=np.diag([sqrt(3),2,sqrt(3)],1)
    for h in (-1,1):
        neg=(T-h*(A+adj(A)))/2
        w1=ident+kron(neg,I,rotation(phi)-I,I)
        w2=ident+kron(neg,I,I,rotation(phi)-I)
        gates=[w1@C,S,adj(C)@adj(S)@w2]
        H=np.zeros((64*d,64*d),complex)
        for j,G in enumerate(gates):
            check(G@K,K@G)
            check(G@adj(G),ident)
            a=slice((j+1)*16*d,(j+2)*16*d)
            b=slice(j*16*d,(j+1)*16*d)
            H[a,b]=hop[j,j+1]*G
        H+=adj(H).copy()
        # The finite probes have tracial equilibrium, separate from their test input.
        eq=kron(gamma,gamma,gamma,I/2,I/2,I/2)
        ref=kron(np.eye(4)/4,eq)
        check(H@ref,ref@H)
        a=.42*h
        z=np.cosh(a)*np.cosh(2*a)
        changed=ref@expm(-a*H)/z
        check(np.einsum('aiaj->ij',changed.reshape(4,64,4,64)),eq)
        def logs(r):
            eig,u=np.linalg.eigh(r)
            assert eig[0]>0
            return act(u,np.diag(np.log(eig)))
        diff=logs(changed)-logs(ref)
        check(diff,-a*H-log(z)*np.eye(len(H)),1.e-10)
        check(tr(changed@diff),a*np.tanh(a)+2*a*np.tanh(2*a)-log(z))
        for t in (.38,1.23,pi/2):
            out=act(expm(-1j*t*H),kron(np.eye(4)/4,state))
            check(tr(kron(np.eye(4),obs)@out),expected*sin(t)**6/2,1.e-11)


def seqval(alpha,t):
    q=(t*alpha)**2-t**4/16
    z=sqrt(abs(q))
    g=(sin(z) if q>0 else sinh(z))/z if z else 1.
    return exp(-.75*t*t)*t*alpha*g


def both(alpha):
    a=alpha/sqrt(2)
    z=a*a/4
    return sqrt(pi/8)*a*(i0e(z)+i1e(z))


def scaling(beta,info,ratio):
    coeff=info/(2*beta**2)
    rows=[]
    for j in range(201):
        alpha=j/40
        t=pi/(2*max(pi/2,alpha))
        v=seqval(alpha,t)
        check(v,expm(np.array([[-t*t/2,-t*alpha],[t*alpha,-t*t]]))[1,0])
        r=both(alpha)
        if j%10==0:
            a=alpha/sqrt(2)
            check(r,quad(lambda x:x*exp(-.5*(x-a)**2)*i1e(a*x),0,np.inf,
                         epsrel=1.e-12,epsabs=1.e-12)[0])
        W=coeff*alpha*alpha
        bound=sqrt(-expm1(-2*ratio*W))
        cl=max(0,1-t*t)  # Trivial absolute-value bound for alpha below pi/2
        assert max(v,r,cl)<=bound+1.e-13
        rows.append([alpha,t,v,cl,r,W,bound])
    save('supply','alpha duration sequential collective_lower paired cost upper',rows)
    print(f'Preparation coefficient {coeff:.10f}, necessary cost at 50% {-log(.75)/(2*ratio):.8g}')
    for alpha in (1,2,4):
        _,t,v,cl,r,W,_=rows[40*alpha]
        print(f'alpha {alpha}, sequential {v:.8g}, collective lower {cl:.8g}, paired {r:.8g}, cost {W:.8g}')
    print(f'alpha 1 requires Ns^2 = {1/beta**2:.10g}')
    # The following uses the exact two-site pulse, to test the scaling independently.
    lam2=sum(weight(2,1))/(4*D)
    p=3*arithmetic()[1]
    u,r,law=clock(2,48)
    w=np.exp(u-log(1.5))
    d2=p*(w*w*law).sum()
    values=[]
    for n in (10**4,10**5,10**6,10**7,10**8,10**9):
        s=1/(beta*sqrt(n))
        l=np.sin(w/sqrt(n*d2))
        c=np.cos(w/sqrt(n*d2))
        x=np.sin(2*lam2*s)*np.cos(r*log(2))/3
        y=np.sin(2*lam2*s)*np.sin(r*log(2))/3
        avg=lambda a:p*(a*law).sum()
        T=np.array([[1+avg(c-1),0,-avg(c*l*x)],[0,1+avg(c-1),-avg(c*l*y)],
                    [avg(l*x),avg(l*y),1-avg(l*l)]])
        v=np.linalg.matrix_power(T,n)[2,0]
        values.append([n,s,v,seqval(1,1),abs(v-seqval(1,1))])
    assert values[-1][-1]<2.e-6
    save('limit','N s isolated_pulse limiting_coefficient error',values)
    print(f'Isolated pulse limit at t = alpha = 1 is {seqval(1,1):.10g}')


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    beta=coefficients()
    curvature,ratio=information()
    routing()
    harmonics()
    collect()
    paired_contact()
    scaling(beta,curvature,ratio)
    if args.plot:
        from figures import draw
        draw()
