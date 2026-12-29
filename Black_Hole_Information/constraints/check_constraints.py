"""Arithmetic constraint, causal completion and spin tests. Python 3.10+."""
import argparse
import csv
from math import factorial, log1p, lcm
import numpy as np
from numpy.testing import assert_allclose
from scipy.special import roots_legendre, gammainc, j0
from scipy.linalg import eigh


def check(a, b, tol=4.e-11):
    assert_allclose(a, b, rtol=tol, atol=tol)


def save(path, names, rows):
    with open(path+'.csv', 'w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(names.split())
        writer.writerows(rows)


def quad(lo=0., hi=1., n=80):
    x, w = roots_legendre(n)
    return lo + (x+1)*(hi-lo)/2, w*(hi-lo)/2


def alpha(p):
    m = 1
    weights = []
    for j in range(1,601):
        m = lcm(m,j)
        weights.append(log1p(1/j)/m)
    return sum(weights[p-1:])/sum(weights)


def prime(p,n):
    # Restrict the marked-prime operator to valuation bins with grouped ends.
    k = np.arange(-n,n+1)
    w = (p-1)/(p+1)*float(p)**(-np.abs(k))
    mass = w.copy()
    mass[[0,-1]] *= p/(p-1)
    root = np.sqrt(mass)
    check(root@root,1)
    edge = alpha(p)*(w[:-1]+w[1:])
    D = np.sqrt(edge)[:,None]*np.diff(np.diag(1/root),axis=0)
    B = D.T@D
    check(B@root,0)
    b,U = eigh(B)
    check(b[0],0)
    b[0]=0
    f,g = root*(p+1)*(k>0), root*(p+1)*(k<0)
    c = (U.T@f)*(U.T@g)
    check(c[0],1)
    return b,c


def static_graph():
    u,w = quad(n=160)
    rows=[]
    for p in (2,3,5,7):
        b,c=prime(p,24)
        m=np.sqrt(b[:,None]+u**2)
        for R in (1.,2.,4.,8.,16.,32.,64.):
            # In units Lambda=1. Evaluate the Green matrix and its fourth derivative.
            green = c @ (np.exp(-R*m)/m) @ (u*w)
            fourth = c @ (m**3*np.exp(-R*m)) @ (u*w)
            a,z=np.sqrt(b),np.sqrt(b+1)
            def diff4(x):
                return np.exp(-R*x)*sum(factorial(4)/factorial(j)*(R*x)**j
                                         for j in range(5))/R**5
            check(green,c@(np.exp(-R*a)-np.exp(-R*z))/R,1.e-10)
            check(fourth,c@(diff4(a)-diff4(z)),2.e-10)
            rows.append([p,R,R*green,fourth])
    save('static','prime R R_times_cross_green fourth_derivative',rows)
    print('Prime graph Green matrix and fourth derivative passed for 28 tests.')


def delay():
    # g = Lambda = 1. The sources test the two disjoint divisibility cells.
    u,w=quad(n=120)
    rows=[]
    for p in (2,3,5,7):
        b,c=prime(p,24)
        m=np.sqrt(b[:,None]+u**2)
        limit=(p-1)*(p+1)**3*alpha(p)**2/(2*p**2)
        check(c.sum(),0.)
        check(c@b,0.)
        check(c@(b**2)/2,limit)
        for t in (0.,.001,.01,.03,.1,.25,.5,1.):
            # t=0 denotes the one-sided limit from inside the cone.
            amplitude=c@(m**4*j0(t*m))@(u*w)
            if t==0.:
                check(amplitude,limit)
            # Independent computation from the series and exact height moments.
            series=0.
            for r in range(18):
                moment=((b+1)**(r+3)-b**(r+3))/(r+3)
                series+=(-t*t/4)**r*(c@moment)/(2*factorial(r)**2)
            check(amplitude,series)
            if t<=.01 and amplitude<=0.:
                raise AssertionError('early response must be positive in this example')
            rows.append([p,t,limit,amplitude])
    save('delay','prime time right_limit interior_response',rows)
    print('32 early-time tests passed for disjoint valuation cells.')



def bands():
    # The scaled p-chain and the ratios of the actual rates use separate checks.
    primes=[j for j in range(2,400) if all(j%k for k in range(2,int(j**.5)+1))]
    rows=[]
    for p,q in zip(primes,primes[1:]):
        d=(p+1)*alpha(p)
        ratio=(q+1)*alpha(q)/d
        k=np.arange(-24,25)
        w=(p-1)/(p+1)*float(p)**(-np.abs(k))
        pi=w.copy()
        pi[[0,-1]]*=p/(p-1)
        D=np.diff(np.diag(1/np.sqrt(pi)),axis=0)
        edge=(w[1:]+w[:-1])/(p+1)
        H=D.T@(edge[:,None]*D)
        check(np.diag(H)[1:-1],np.where(k[1:-1]==0,2/p,1+1/p))
        check(np.diag(H,1)[1:-1],-1/np.sqrt(p))
        t=np.linalg.eigvalsh(H)
        check(t[0],0.)
        lower=(1-1/np.sqrt(p))**2
        upper=(1+1/np.sqrt(p))**2
        if not (lower-1.e-12<=t[1]<=t[-1]<=upper+1.e-12):
            raise AssertionError('prime chain bounds failed')
        rows.append([p,q,d,ratio,lower,t[1],t[-1],upper])
    save('bands','p q d_p d_q_over_d_p lower min_positive max_positive upper',rows)
    print(f'{len(rows)} prime chains passed the spectral band tests.')


def distances():
    # The time test phi(t) = t exp(-(t^2-R^2)/2) on t >= R
    # corresponds to F(s)=exp(-s^2/2) in the radial Fourier calculation.
    s,v=quad(0.,11.,512)
    rows=[]
    for N in (2.,4.,8.,16.,32.,64.):
        m,w=quad(0.,N,260)
        direct=j0(np.outer(m,s))@(s*v*np.exp(-s*s/2))
        check(direct,np.exp(-m*m/2))
        for d in (0.,.5,1.,2.,3.):
            angle=j0(m*d)
            R=1.
            D=np.hypot(R,d)
            force=(w*np.exp(-R*m))@angle
            time=(w*m*direct)@angle
            expected=np.exp(-d*d/2)
            if (abs(force-1/D)>np.exp(-R*N)/R+1.e-10
                or abs(time-expected)>np.exp(-N*N/2)+2.e-10):
                raise AssertionError('transverse test missed its tail bound')
            rows.append([N,d,D,force,1/D,time,expected])
    save('distances','N d arrival static static_limit time_test time_limit',rows)
    print('30 transverse phase checks passed for the static and retarded limits.')


def tail():
    def integral(lower,t):
        u,w=quad(lower,1.)
        return w@(u**4*np.exp(-t*u))
    rows=[]
    for t in np.linspace(0.,48.,193):
        I=integral(0.,t)
        form=.2 if t==0 else 24*gammainc(5,t)/t**5
        check(I/form,1,2.e-10)
        d=.5*integral(.5,t)/I
        check(d,.5*(1-integral(0.,t*.5)/(32*I)),2.e-10)
        rows.append([t,I,d])
    save('cancellation','separation weight fractional_high_band_residual',rows)
    for i in (0,16,64,128,192):
        print('t = %g    weight %.9g   high-band discrepancy %.9g'%tuple(rows[i]))
    return rows


def spectrum():
    # A discrete analogue of equality of Laplace transforms, known masses.
    u,w=quad(n=6)
    data=2*u*w
    E=np.exp(-np.outer(np.arange(1,7),u))*u**3
    matched=2*data
    # Change the two largest masses but exactly hide the change at R=1.
    adjusted=matched.copy()
    diff=.45*matched[-1]
    adjusted[-1]-=diff
    adjusted[-2]+=diff*E[0,-1]/E[0,-2]
    check(E[0]@adjusted,E[0]@matched)
    test=E@adjusted
    if np.max(abs(test-E@matched))<1.e-6:
        raise AssertionError('multiple distances must distinguish these spectra')
    recovered=np.linalg.solve(E,test)
    check(recovered,adjusted,1.e-7)
    save('spectrum','mass matched_weight perturbed_weight recovered_weight',
         zip(u,matched,adjusted,recovered))
    print('Six-mass recovery, condition %.6g and max error %.2g'%
          (np.linalg.cond(E),max(abs(recovered-adjusted))))



eta=np.diag([-1.,1.,1.,1.])


def conserved(k,omega,S):
    T=np.zeros((4,4))
    j=S@k/omega
    T[1:,1:]=S
    T[1:,0]=T[0,1:]=j
    T[0,0]=j@k/omega
    check(np.r_[-omega,k]@T,0)
    return T


def trace(T):
    return np.trace(eta@T)


def cov(T,U):
    return np.trace(eta@T@eta@U)-trace(T)*trace(U)/2


def project(T,n):
    P=np.eye(3)-np.outer(n,n)
    X=P@T[1:,1:]@P
    return X-np.trace(X)*P/2


def split(T,U,k,omega):
    L=k@k
    n=k/np.sqrt(L)
    tt=np.sum(project(T,n)*project(U,n))/(L-omega**2)
    z=T[0,0]*U[0,0]*(1+omega**2/L)/2
    z+=(T[0,0]*np.trace(U[1:,1:])+U[0,0]*np.trace(T[1:,1:]))/2
    z-=2*T[0,1:]@U[0,1:]
    return tt,z/L


def exchanges():
    rng=np.random.default_rng(13406)
    records=[]
    for _ in range(400):
        k=rng.normal(size=3)
        k=k/np.linalg.norm(k)*rng.uniform(.6,2.)
        omega=np.linalg.norm(k)*rng.choice([-.8,.5,1.4,-1.8])
        q=np.r_[omega,k]
        L=k@k
        D=L-omega**2
        def draw():
            S=rng.normal(size=(3,3))
            return conserved(k,omega,(S+S.T)/2)
        T,U=draw(),draw()
        tt,c=split(T,U,k,omega)
        check(tt+c,cov(T,U)/D)
        # Null Ricci contraction using a conserved test.
        axis=rng.normal(size=3)
        ell=np.r_[1.,axis/np.linalg.norm(axis)]
        b=q@eta@ell
        P=(D*np.outer(ell,ell)+b*b*eta-b*(np.outer(q,ell)+np.outer(ell,q)))/2
        check(q@eta@P,0)
        check(trace(P),b*b)
        h=2*(eta@T@eta-trace(T)*eta/2)/D
        check(np.sum(P*h),ell@eta@T@eta@ell)
        # The special compact longitudinal potential.
        V=conserved(k,omega,np.diag([omega**2,0.,0.]))
        x=k[0]
        m2=L-x*x
        tt,c=split(V,V,k,omega)
        check(tt,omega**4*m2**2/(2*L**2*D))
        check(c,(x**4/L+omega**2*(x**4/L**2-2*x*x/L))/2)
        check(2*(tt+c),(x*x-omega**2)**2/D)
        check(omega**4/(L**2*D),1/D-1/L-omega**2/L**2)
        for a in (0.,.25,.5,.9,1.):
            check(2*a*cov(V,V)+(1-a)*trace(V)**2,trace(V)**2)
    print('400 conserved-source tests passed for wave, constraint and Ricci contractions.')
    for a in (0.,.25,.5,.9,1.):
        k=np.array([0.,0.,1.])
        screens=[np.diag([1.,-1.,0.]),np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,0.]]),
                 np.diag([1.,1.,0.])]
        probes=[conserved(k,1.,S/np.sqrt(2)) for S in screens]
        R=np.array([[2*a*cov(p,q)+(1-a)*trace(p)*trace(q) for p in probes]
                    for q in probes])
        check(R,2*np.diag([a,a,1-a]))
        first=conserved(k,1.,np.diag([1.,0.,0.]))
        second=conserved(k,1.,np.diag([0.,1.,0.]))
        def residue(X,Y):
            return 2*a*cov(X,Y)+(1-a)*trace(X)*trace(Y)
        mixed=residue(first,second)
        check(mixed,1-2*a)
        check(residue(first,first),1.)
        check(residue(second,second),1.)
        records.append([a,*np.diag(R),1.,a,mixed])
    save('polarizations',
         'tensor_fraction plus cross trace static_ratio focused_ratio orthogonal_residue',
         records)
    print('The orthogonal stress test resolves five tensor fractions.')


def profiles():
    rows=[]
    for c in [.25,.5,.75,1.]:
        for d in np.linspace(.01,1.,100):
            # Split quadrature at the jump. The source controls both legs.
            u,w=quad(0.,min(c,d))
            ratio=w@(2*u)/d**2
            check(ratio,min(1.,(c/d)**2))
            rows.append([c,d,ratio])
    save('profiles','height_transition probe_limit contact_ratio',rows)
    print('400 height-filter integrals agree with the predicted compression.')
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    static_graph()
    delay()
    bands()
    distances()
    series=tail()
    spectrum()
    exchanges()
    bands=profiles()
    if args.plot:
        from figures import draw
        draw(series,bands)
    print('All tests passed. The physical identifications are conditional.')
