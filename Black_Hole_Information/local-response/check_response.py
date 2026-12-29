"""Finite checks for local modular response. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, gcd, lcm, log, pi, sqrt, exp, sin, cos

import numpy as np


# Integer volume and logarithm enclosures adapted from the continuous study.
def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


J=48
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


@lru_cache(None)
def weight(a,b):
    x,y=volume(a,b)
    u,v=volume(a*a,b*b)
    # w=2 lambda
    return 2*x*x*u*D//V1**3,up(2*y*y*v*D,V0**3)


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


def comm(A,B):
    return A@B-B@A


def fifth(H,Y):
    C = comm(H,Y)
    return comm(C,comm(C,Y))


def add(A,B):
    return np.kron(A,np.eye(len(B)))+np.kron(np.eye(len(A)),B)


def exponent(B):
    # skew-Hermitian input
    assert np.max(abs(B+B.conj().T))<1.e-14
    d,U = np.linalg.eigh(1j*B)
    return (U*np.exp(-1j*d))@U.conj().T


def check_modular(lam):
    q,t=1.5,.34
    X=np.array([[0.,1.],[1.,0.]])
    A=np.array([[0.,-1.],[1.,0.]])
    G=lam*X
    K=lam*sin(t*log(q))*A
    weights=np.array([1.,q])/(1+q)
    def sigma(B,time):
        V=np.diag(weights**(1j*time))
        return V@B@V.conj().T
    def echo(g):
        v=exponent(1j*g*G)
        def coc(s):
            return v@sigma(v.conj().T,s)
        return coc(-t).conj().T@coc(t)
    eps=.0001
    derivative=(echo(eps)-echo(-eps))/(2*eps)
    chi=np.trace(np.diag(weights)@comm(X,K))
    assert np.max(abs(derivative-2*K))<2.e-11
    assert abs(chi-2*lam*(1-q)/(1+q)*sin(t*log(q)))<1.e-16
    print(f'Modular comparison derivative error {np.max(abs(derivative-2*K)):.3g}.')
    # Nontrivial stress test with a shared frequency and independent clocks.
    H1,H2=.8*X,.7*X
    Y1,Y2=.3*A,-.4*A
    B=fifth(add(H1,H2),add(Y1,Y2))
    C=add(fifth(H1,Y1),fifth(H2,Y2))
    assert np.max(abs(B-C))<1.e-14
    assert np.max(abs(exponent(B)-np.kron(exponent(fifth(H1,Y1)),
                                           exponent(fifth(H2,Y2)))))<1.e-13
    Y=add(Y1,Y2)
    err=np.max(abs(Y@Y@Y-add(Y1@Y1@Y1,Y2@Y2@Y2)))
    assert err>.05
    print(f'Nested commutators compose. Scalar cubic fails by {err:.3f} in max entry.')


def check_lists():
    count=0
    rows=[]
    for n in range(2,9):
        for sites in combinations(range(1,9),n):
            qs=sorted({Q(j,i) for i,j in combinations(sites,2)})
            mats=[]
            for q in qs:
                V=np.array([[int(i==q*j) for j in sites] for i in sites])
                d=np.diag(V.T@V-V@V.T)
                B=fifth(V+V.T,V-V.T)
                exact=4*(d[:,None]-d)**2*(V-V.T)
                assert np.array_equal(B,exact)
                mats.append(B)
                count+=1
            assert abs(mats[-1][-1,0])==16 and np.count_nonzero(mats[-1])==2
            assert np.linalg.matrix_rank(np.vstack(mats))==n
            rows.append(('-'.join(map(str,sites)),n,len(qs),n))
    assert len(rows)==247
    save('lists','sites dimension frequencies rank',rows)
    print(f'{len(rows)} finite lists, {count} exact marked commutator identities.')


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


def oscillator():
    low,high=seed(24,128),seed(48,256)
    assert np.max(abs(low/high-1))<1.e-9
    print(f'Thermal occupation {high[5]:.11g}, energy constant {high[6]:.11g}.')
    return high[5],high[6]


def signal(t,w,g,N,kappa,lam,delta,law):
    phi=g*lam*np.sin(t*log(1.5))
    if law==5:
        phi=16*(g*lam)**5*np.sin(t*log(1.5))**3
    theta=1.5*delta
    y=2*np.sin(phi/2)**2
    det=1+2*N*(1+N)*y
    signed=theta*np.sum(w*np.sin(phi))
    record=delta*np.sum(w*(-np.expm1(-(1+2*N)*y/det))/det)
    energy=theta*np.sum(w*4*kappa*y)
    return np.array([signed,record,energy])


def scan(N,kappa,lam,delta):
    rows=[]
    d=log(1.5)
    def law(order):
        x,w=np.polynomial.legendre.leggauss(order)
        u=d*(1+x)/2
        t=u[:,None]-u
        W=w[:,None]*w*np.exp(u)*(d/2)
        assert abs(W.sum()-1)<1.e-13
        assert abs((W*t).sum()-(1-2.5*d))<1.e-13
        return t,W
    fine,coarse=law(32),law(16)
    for i in (1,5):
        for g in np.logspace(-2,0,65):
            args=(g,N,kappa,lam,delta,i)
            a=signal(*fine,*args)
            b=signal(*coarse,*args)
            assert np.max(abs(a/b-1))<1.e-11 and a[0]<0 and np.min(a[1:])>0
            rows.append([i,g,*a])
        z=np.array(rows[-65:])
        slope=np.log(abs(z[16,2:]/z[0,2:]))/log(z[16,1]/z[0,1])
        assert np.max(abs(slope-[i,2*i,2*i]))<1.e-7
        print('Law %d, unit gain. Mean %.9g, record %.9g, energy %.9g.'%(i,*a))
        print('Orders %.6f %.6f %.6f.'%tuple(slope))
    save('responses','degree gain signed_mean record_difference field_energy',rows)
    return rows

def check_rotation(N,kappa):
    # Independent number basis computation of equation (13).
    # Thermal oscillator displaced by real alpha, number probability via
    # Laguerre polynomials expanded into a finite nonnegative sum.
    def law(alpha,m):
        y=alpha**2/(N*(1+N))
        poly=sum(comb(m,k)*y**k/factorial(k) for k in range(m+1))
        return (N/(1+N))**m*exp(-alpha**2/(1+N))*poly/(1+N)
    size=26
    rows=[]
    for alpha in (0.,.5,1.):
        p=[law(alpha,i) for i in range(size)]
        r=[law(0.,i) for i in range(size)]
        assert abs(sum(p)-1)<2.e-15
        for phi in (.01,.2,.7,1.25,2.1):
            c,s=cos(phi),sin(phi)
            exact=0.
            for m,n in product(range(size),repeat=2):
                # The second mode is thermal. The total number is conserved,
                # so only diagonal entries of the first mode contribute.
                diag=sum(comb(m,j)*comb(n,j)*c**(m+n-2*j)*(-s*s)**j
                         for j in range(min(m,n)+1))
                exact+=p[m]*r[n]*diag
            y=1-c
            D=1+2*N*(1+N)*y
            expected=exp(-alpha**2*(1+2*N)*y/D)/D
            assert abs(exact-expected)<1.e-13
            vac=1/D
            assert 4*kappa*y >= pi*(1-vac**2)/4
            rows.append([alpha,phi,exact,expected,abs(exact-expected)])
    save('rotation','displacement angle number_sum gaussian absolute_difference',rows)
    print('15 number basis comparisons agree with Gaussian formula within 1e-13.')


def density_checks():
    # Finite matrix algebra sanity check of (20). No localization assumed.
    rng=np.random.default_rng(741)
    rows=[]
    for d in (2,3,4,8):
        weights=np.array([1.6**j for j in range(d)])
        weights/=weights.mean()
        c=weights.min()
        for j in range(16):
            W=np.linalg.qr(rng.normal(size=(3*d,3*d))+
                           1j*rng.normal(size=(3*d,3*d)))[0].reshape(3,d,3,d)
            b=weights[j%d]
            cut=weights*(weights<=b)
            forward=(abs(W[1:,:,0,:])**2).sum(axis=(0,1))
            reverse=(abs(W[0,:,1:,:])**2).sum(axis=(0,1))
            tr=forward.mean()
            assert abs(tr-reverse.mean())<1.e-14
            actual=(weights*forward).mean()
            back=(cut*reverse).mean()
            assert back<=b*tr+1.e-14 and b*tr<=(b/c)*actual+1.e-14
            rows.append([d,b,tr,actual,back,b*tr,(b/c)*actual])
    save('density','dimension cutoff trace_mass actual_mass reverse_cut trace_bound state_bound',rows)
    print('64 tracial and nontracial slice comparisons passed.')


def statistics(N):
    # Signed outcome measured at unit angular gain in a repeated Bernoulli
    # experiment. A dimensionless test case for (6), not an ATG estimate.
    rows=[]
    for r in (1,3,5):
        for j in range(0,13):
            n=10**j
            u=.5**r*n**(-r/2)
            shift=.5*exp(-(1+2*N)/8)*sin(u)
            x=2*shift
            # D((1+x)/2 || 1/2) as an even series to avoid cancellation.
            nd=n*sum(x**(2*k)/((2*k)*(2*k-1)) for k in range(1,60))
            asymptotic=2*n*shift**2
            assert abs(nd/asymptotic-1) <= .5*x*x+1e-14
            rows.append([r,n,shift,nd,asymptotic])
    save('trials','order copies probability_shift total_KL quadratic_estimate',rows)
    print('39 trial scaling comparisons passed.')
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    lam,delta=arithmetic()
    check_modular(lam)
    check_lists()
    N,kappa=oscillator()
    data=scan(N,kappa,lam,delta)
    check_rotation(N,kappa)
    density_checks()
    stats=statistics(N)
    if args.plot:
        from figures import draw
        draw(data,stats)
    print('Finite checks passed. The continuum conclusions use the analytic proofs.')
