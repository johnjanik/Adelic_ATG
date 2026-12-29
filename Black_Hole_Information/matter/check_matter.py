"""Checks for local and arithmetic matter transfer. All logs are natural."""
import argparse
import csv
import math
from math import exp, log, pi, sqrt, sin, cos
from itertools import product

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import brentq
from scipy.special import roots_legendre


def check(a, b, tol=3e-12):
    assert_allclose(a, b, rtol=tol, atol=tol)


def save(name, columns, rows):
    with open(name+'.csv', 'w', newline='') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def mass(j, u):
    z = 1-u
    return log(1+1/j) if not z else (1/j)**z*(-math.expm1(-z*log(1+1/j)))/z


def window(u, cap=96):
    ell, total = 1, 0.
    for j in range(1, cap+1):
        ell = math.lcm(j, ell)
        total += mass(j, u)/ell
    return total


def source(q, u):
    return mass(q, u)/(math.lcm(*range(1, q+1))*window(u))


p, t, c = source(2, 1.), source(2, 0.), source(4, 1.)
i0, i1 = 1, 12  # 001 and 110 in base three
K = np.array([0., 1., 0.])
basis = np.array(list(product(range(3), repeat=3)))
check(basis[[i0,i1]], [[0,0,1],[1,1,0]])


def rel(new, ref):
    return sum(a*log(a/b) for a, b in zip(new, ref) if a > 0)


def rot(dim, i, j, angle):
    a = np.eye(dim)
    a[i, i] = a[j, j] = cos(angle)
    a[j, i], a[i, j] = sin(angle), -sin(angle)
    return a


def collisions():
    check([window(0.), window(1.)], [.6024088881, .9685743910], 1.e-10)
    rows = []
    for u in np.linspace(0., 1., 41):
        check(window(u), window(u, 64))
        r = source(4, u)
        w = np.array([[p, p/2, 1-1.5*p], [t, t, 1-2*t],
                      [r, r*4**(-u), 1-r*(1+4**(-u))]])
        dist = np.prod(w[np.arange(3), basis], axis=1)
        H = np.array([K, K, 2*K])*log(2.)
        energy = H[np.arange(3), basis]
        check(energy[i0].sum(), energy[i1].sum())
        for theta in (pi/8, pi/4, pi/2):
            U = rot(27, i0, i1, theta)
            out = U@np.diag(dist)@U.T
            post = out.diagonal()
            gain = p*t*r*(4**(-u)-.5)*sin(theta)**2
            check(out.trace(), 1.)
            check(np.linalg.eigvalsh(out), np.sort(dist))
            marg = [np.bincount(basis[:, k], weights=post, minlength=3) for k in range(3)]
            check(marg[0]-w[0], [-gain, gain, 0.])
            check((post-dist)@energy, np.array([1., 1., -2.])*gain*log(2.))
            D = -(post-dist)@np.log(dist)
            check(D, (1-2*u)*log(2.)*gain)
            costs = [rel(m, ref) for m, ref in zip(marg, w)]
            if min(D, D-sum(costs)) < -1.e-14:
                raise AssertionError('entropy production')
            prefix=1-log(2.)/window(1.)
            # The unused remainder has the same conditional position law as before.
            low_fraction=(prefix-p)/w[0,2]
            threshold=marg[0][0]+marg[0][2]*low_fraction
            check(threshold-prefix,-gain)
            check(.5*np.sum(abs(marg[0]-w[0])),abs(gain))
            rows.append([u, theta, r, gain, gain*log(2.), D, *costs, D-sum(costs),
                         prefix,threshold])
    save('transfer', 'power angle source4 delta target_K joint_D target_D hot_D aux_D mutual_total prefix_before prefix_after', rows)
    ds = -p*t*source(4, .5)*log(2.)
    def move(u):
        return p*t*source(4, u)*(4**(-u)-.5)
    check((move(.50001)-move(.49999))/.00002, ds, 1.e-11)
    print('V %.12f  Z %.12f  p %.12f  t %.12f  c %.12f' % (window(0.),window(1.),p,t,c))
    print('123 collisions. Heat %.12g  cool %.12g  balance slope %.12g  FI %.12g'
          % (p*t/2, -p*t*c/4, ds, 3*ds**2/p))
    print('Cold run. Target modular change %.12g  joint cost %.12g  target cost %.12g'
          % (rows[-1][4],rows[-1][5],rows[-1][6]))
    print('Threshold %.10f -> %.10f' % tuple(rows[-1][-2:]))
    return rows


def repeats():
    rows = []
    for u in (0., .25, .5, .75, 1.):
        a, b = t*source(4, u)*4**(-u), t*source(4, u)
        z = a/(a+b)
        T = np.array([[1-a, b], [a, 1-b]])
        for n in (0,1,4,16,64,256,1024,4096,16384):
            r = z+(1/3-z)*(1-a-b)**n
            check((np.linalg.matrix_power(T, n)@[2/3, 1/3])[1], r)
            rows.append([u,n,a,b,r,z,1.5*p*(r-1/3)])
    save('repeats','power contacts up down conditional_high limit delta',rows)
    print('45 repeated contact checks. Cold high weight at 1024 contacts %.10f.' % rows[-3][4])
    return rows


def coherence():
    w = np.array([p,p/2,1-1.5*p])
    mu = p*p/2
    base = np.kron(w,w)
    rows = []
    for e in np.linspace(-.95,.95,39):
        rho = np.diag(base)
        rho[1,3] = rho[3,1] = mu*e
        # Mixture of four phase-correlated product states.
        mixed = np.zeros((9,9),complex)
        for z in (1,1j,-1,-1j):
            side = np.zeros((3,3),complex)
            side[1,0] = z*sqrt(mu*abs(e))
            side[0,1] = side[1,0].conj()
            mixed += np.kron(np.diag(w)+side, np.diag(w)+np.sign(e)*side)/4
        check(mixed,rho)
        check(np.trace(rho.reshape(3,3,3,3),axis1=1,axis2=3),np.diag(w))
        expected = mu*((1+e)*log(1+e)+(1-e)*log(1-e))
        eig = np.linalg.eigvalsh(rho)
        check(eig@np.log(eig)-base@np.log(base), expected)
        for a in (pi/8,pi/4,pi/2):
            U=rot(9,1,3,a)
            out=(U@rho@U.T).diagonal()
            gain=out.reshape(3,3)[1].sum()-w[1]
            check(gain,mu*e*sin(2*a))
            if abs(a-pi/4)<1.e-9:
                check(rel(out,base),expected)
            rows.append([e,a,gain,expected,rel(out,base)])
    save('correlation','coherence angle delta minimum_D final_diagonal_D',rows)
    print('117 correlation readouts and 39 separable decompositions. Pair mass %.10f.' % mu)
    return rows


def replicas():
    w=1-log(2.)/window(1.)
    rows=[]
    first=-p*t*source(4,.5)*log(2.)
    cross=log(4/3)/(36*window(1.))
    pair=source(3,1.)*(1+1/3)
    for h in (-.75,.75):
        for j in range(1,11):
            n=4**j
            u=.5+h/sqrt(n)
            delta=p*t*source(4,u)*(4**(-u)-.5)
            # Stable evaluation of n times the diagonal divergence.
            entropy=n*((p-delta)*math.log1p(-delta/p)+(p/2+delta)*math.log1p(2*delta/p))
            target=h*h*1.5*first**2/p
            mean=-sqrt(n)*delta/sqrt(w*(1-w))
            # Local rotation for the edge C3->D3. Only D3 meets a changed cell.
            after=pair+cross*(2*delta/p)
            x=2*sin(.5/sqrt(n))**2
            before_log=n*math.log1p(-pair*x)
            after_log=n*math.log1p(-after*x)
            Y_shift=abs(exp(after_log)-exp(before_log))
            variance=after*(1-after)*x*x
            covariance=exp(after_log)*sqrt(math.expm1(n*math.log1p(variance/(1-after*x)**2)))
            if covariance>sqrt(n*variance)+1.e-13: raise AssertionError('mixed moments')
            if Y_shift>n*abs(after-pair)*x+1.e-13: raise AssertionError('word stability')
            rows.append([h,n,mean,entropy,target,Y_shift,covariance,sqrt(n*variance)])
        check(entropy/target,1.,.003)
    save('replica','h copies normalized_prefix_shift D_product D_limit word_difference mixed_bound simple_bound',rows)
    print('20 replicated tests. At h=0.75, n=1048576, position cost %.10g, arrow difference %.10g.'
          % (rows[-1][3],rows[-1][5]))


def moments(cap):
    # f(v)=sin(pi*v)^4*cos(16*pi*v) on [0,1], extended by zero.
    k=np.array([*range(6,11),*range(-10,-5)])
    a=np.tile([1.,-4.,6.,-4.,1.],2)/32
    nodes, weights = roots_legendre(24)
    x=(np.arange(cap)[:,None]+(1+nodes)/2).ravel()
    w=np.tile(weights/2,cap)
    ft=np.sinc(x[:,None]+k)@(a*(-1.)**k)
    I=np.array([2*pi*np.dot(w*ft**2,(2*pi*x)**(j+1)) for j in range(4)])
    check(I[[1,3]], [pi*np.sum((a*(2*pi*k)**j)**2) for j in (1,2)], 3e-10)
    return I


def ratios(u):
    z=brentq(lambda z:z*(1-z)**2-t,0.,1/3,xtol=1e-15)
    return np.array([1-2*p,.5,z,z,1-source(4,u)/(1-4**(-u)),4**(-u)])


def local():
    I=moments(384)
    check(I,moments(192),1.e-9)
    a,b,d,e=I
    w=sqrt(a/d)
    n=(sqrt(a*d)/b-1)/2
    W=np.array([b+2*w*d+w*w*e,b-2*w*d+w*w*e])/(4*w*b)
    check([(a+j*2*w*b+w*w*d)/(4*w*b) for j in (1,-1)],[1+n,n])
    print('Local wave moments', ' '.join('%.10g'%v for v in I))
    print('Seed occupation %.10g  energy integrals %.10f %.10f' % (n,*W))
    rows=[]
    for u in (.5,1.):
        for j,q in enumerate(ratios(u)):
            N=q/(1-q)
            z=(N-n)/(1+2*n)
            r=math.asinh(sqrt(z))
            check(n+math.sinh(r)**2*(1+2*n),N)
            weights=W*(1+z)+z*W[::-1]
            rows.append([u,j,q,N,r,*weights])
            if j%2:
                q0=rows[-2][2]
                low=(1-q0)*(1-q)*(q if j==3 else 1.)
                high=(1-q0)*(1-q)*(q0 if j==3 else q)
                check([low,high],{1:[p,p/2],3:[t,t],5:[source(4,u),source(4,u)*4**(-u)]}[j])
    save('modes','power index ratio occupation squeeze annihilator_energy creator_energy',rows)
    return rows, n, W


def contact_energy(rows):
    # Over the two selected occupation vectors and their one-step neighbors,
    # evaluate each commutator independently by acting on a sparse basis.
    src=(0,0,0,1,0,1)
    dst=(0,1,1,0,0,0)
    ratios0=ratios(1.)
    weights=np.array([a[-2:] for a in rows[6:]])
    def prob(a):
        return np.prod((1-ratios0)*ratios0**a)
    check([prob(src),prob(dst)],[p*t*c/4,p*t*c/2])
    def step(v,j,k):
        x=list(v)
        x[j]+=k
        return tuple(x)
    def direct(th,j,k):
        def gate(v):
            if v==src: return [(src,cos(th)-1),(dst,sin(th))]
            if v==dst: return [(dst,cos(th)-1),(src,-sin(th))]
            return []
        agg=0.
        for v in {src,dst,step(src,j,-k),step(dst,j,-k)}:
            if v[j]<0: continue
            terms={}
            for y,val in gate(v):
                terms[step(y,j,k)]=val*sqrt(y[j]+int(k>0))
            for y,val in gate(step(v,j,k)):
                terms[y]=terms.get(y,0.)-val*sqrt(v[j]+int(k>0))
            agg+=prob(v)*sum(a**2 for a in terms.values())
        return agg
    out=[]
    for th in np.linspace(0.,pi/2,25):
        D=1-cos(th)
        s2=sin(th)**2
        total=0.
        for j,l in enumerate(ratios0):
            terms=np.zeros(2)
            for a,b in [(src,dst),(dst,src)]:
                x,y=a[j],b[j]
                terms[0]+=prob(a)*(D*D*x+s2*y+2*D*l*(x+1))
                terms[1]+=prob(a)*(D*D*(x+1)+s2*(y+1)+2*D*x/l)
            check(terms,[direct(th,j,-1),direct(th,j,1)])
            total+=weights[j]@terms
        change=-p*t*c*s2/4
        if pi*total < -change*log(2.)-1e-14: raise AssertionError('local data processing')
        out.append([th,change,total,pi*total,-change*log(2.)])
    save('contact','angle delta length_energy halfline_D joint_D',out)
    print('300 commutators. Full contact L*E %.10f  D0 %.10f' % tuple(out[-1][2:4]))
    return out


def squeeze_signal(n,W):
    def r(u):
        q=ratios(u)[4:]
        return np.arcsinh(np.sqrt((q/(1-q)-n)/(1+2*n)))
    out=[]
    for u in np.linspace(.4,1.,61):
        z=r(u)-r(.5)
        nc=(np.cosh(z)-1)**2
        sc=np.sinh(z)**2
        E=2*np.sum(W[0]*(nc*n+sc*(1+n))+W[1]*(nc*(1+n)+sc*n))
        delta=p*t*source(4,u)*(4**(-u)-.5)
        D=rel([p-delta,p/2+delta],[p,p/2])
        if D>pi*E+1.e-13: raise AssertionError('local detector')
        out.append([u,delta,E,pi*E,D])
    save('signal','power delta length_energy halfline_D target_D',out)
    deriv=(r(.50001)-r(.49999))/.00002
    coeff=2*np.dot(deriv,deriv)*(W[0]*(1+n)+W[1]*n)
    print('Signed source L*E quadratic coefficient %.10g, 61 samples.'%coeff)
    tangent=sqrt((deriv@deriv)*((1+n)**2+n**2))
    floor=p*t*source(4,.5)*log(2)/(sqrt(2)*tangent)
    print('Tangent %.10g  rms modular motion lower bound %.10g' % (tangent,floor))
    return out


def near_stationary():
    # The log-position waveform on [-1,0] is sin(pi*y)^4 with L2 derivative norm N.
    # Its Fourier transform, up to a phase, is a shifted sum of sinc functions.
    h=pi*sqrt(5/8)
    gj=lambda s: (4*pi*np.sin(pi*s)**3*np.cos(pi*s)/h)**2
    def transform_sq(k):
        u=k/(2*pi)
        f=.375*np.sinc(u)+.25*(np.sinc(u+1)+np.sinc(u-1))
        f+=.0625*(np.sinc(u+2)+np.sinc(u-2))
        return (k*f/h)**2
    y,w=roots_legendre(160)
    y=(y+1)/2
    w=w/2
    check(w@gj(y),1.)
    k=np.arange(.025,700.,.05)
    dk=.05
    sq=transform_sq(k)
    check(sq.sum()*dk/pi,1.,1e-9)
    out=[]
    for ell in (2,4,8,12,16,24,32,48,64,96,128,192,256,384,512):
        freq=k/ell
        a=log(2.)*freq
        nu=dk*sq*freq/np.tanh(pi*freq)
        norm=nu.sum()
        overlap=nu@np.cos(a)+1j*(dk*sq*freq)@np.sin(a)
        motion=sqrt(exp(-norm)*(np.sinh(norm)-np.sinh(overlap).real)/2)
        bias=.5*exp(-norm/2)*sin(1.)
        cost=ell+log(w@(gj(y)*np.exp(-ell*y))/(4*pi))
        # Independent integration using the Fourier series of sin^6(pi*y)*cos^2(pi*y).
        coeff=np.polynomial.polynomial.polymul(
            np.polynomial.polynomial.polypow([-.25,.5,-.25],3),[.25,.5,.25])
        gold=(4*pi/h)**2*(-np.expm1(-ell))*sum(
            v*ell/(ell**2+(2*pi*(i-4))**2) for i,v in enumerate(coeff))
        check((w@(gj(y)*np.exp(-ell*y)))/gold,1.,1e-4)
        if .5>2*pi*exp(cost)+1.e-10: raise AssertionError('two cuts')
        check(exp(-norm)*(norm-overlap.real)/2 <= motion**2+1.e-13, True)
        out.append([ell,norm,bias,motion,motion*ell,cost,cost/ell])
    save('dilation','width variance bias defect scaled_defect log_LE ratio',out)
    print('Logarithmic pulses at width 512. Bias %.9g  motion %.9g  log(L*E) %.9g'
          % (out[-1][2],out[-1][3],out[-1][5]))
    return out


def bands():
    # Stress test the spectral estimate on finite log-momentum arrays.
    gen=np.random.default_rng(695)
    rows=[]
    for width in [2,5,10,30,100,300]:
        ind=np.arange(-12*width,12*width+1)
        for offset in (0,7,41):
            amplitude=np.exp(-.25*((ind-offset)/width)**2)
            amplitude*=.5/np.linalg.norm(amplitude)
            defects=np.linalg.norm(np.diff(np.r_[0.,amplitude,0.]))
            if max(amplitude**2)>.5*defects+1e-14: raise AssertionError("single band")
            for m in (1,4,12,48):
                # Underflow and overflow tails are replaced by asymptotic 1 and 0.
                logx=(ind+gen.uniform(size=len(ind)))*log(2.)
                def mult(x):
                    z=np.exp(np.clip(x,-60.,60.))
                    v=np.exp(1.5j*z)*np.sinc(z/(2*pi))
                    v[x>60.]=0.
                    return v
                diff=mult(logx-m*log(2.))-mult(logx)
                second=np.linalg.norm(amplitude*diff)**2
                bound=(4*m+13)*defects/2
                if second>bound+1e-10: raise AssertionError('spectral bound')
                rows.append([width,offset,m,defects,second,bound])
    save('bands','width offset m defect second_moment upper_bound',rows)
    print('72 log-momentum checks for the uniform bound.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    options=parser.parse_args()
    a=collisions()
    b=repeats()
    g=coherence()
    replicas()
    rows,n,W=local()
    d=contact_energy(rows)
    e=squeeze_signal(n,W)
    f=near_stationary()
    bands()
    if options.plot:
        from figures import draw
        draw(a,b,g,d,e,f)
    print('Checks passed. The local code does not preserve the ambient modular action.')
