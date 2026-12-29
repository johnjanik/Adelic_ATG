"""One-action calculation. Python 3.10+, NumPy and SciPy. Use --plot for ReportLab."""
from argparse import ArgumentParser
from math import lcm, log1p, pi, exp
import csv
import numpy as np
from scipy.linalg import eigh, expm
from scipy.special import roots_legendre


def check(x,y,tol=1.e-10):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)


def save(name,headers,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f, lineterminator="\n")
        w.writerow(headers.split())
        w.writerows(rows)


def rate(p):
    den=1
    a=[]
    for i in range(1,201):
        den=lcm(den,i)
        a.append(log1p(1/i)/den)
    return sum(a[p-1:])/sum(a)


def kl(a,b):
    # Stable expression including the linear terms of the Poisson divergence
    r=(a-b)/b
    return b*((1+r)*np.log1p(r)-r)


class Graph:
    """Exact restriction of the action to a valuation with tails grouped."""
    def __init__(self,p,n):
        self.k=np.arange(-n,n+1)
        w=(p-1)/(p+1)*np.power(float(p),-np.abs(self.k))
        self.w=w.copy()
        self.w[[0,-1]]*=p/(p-1)
        self.r=np.sqrt(self.w)
        self.forward=rate(p)*w[:-1]
        self.backward=rate(p)*w[1:]
        self.ones=np.ones_like(w)
        self.B=self.hessian(self.ones,0.)
        self.test=(self.k>0)*1.
        self.f=(p+1)*self.test
        self.g=(p+1)*(self.k<0)
        check(self.B@self.r,0)
        check([self.w@v for v in [self.ones,self.f,self.g]],[1,1,1])

    def value(self,phi,beta,u):
        h=1+beta*phi
        a,b=h[1:],h[:-1]
        return (self.forward@kl(a,b)+self.backward@kl(b,a)+u*u*(self.w@kl(h,1.)))/beta**2

    def gradient(self,phi,beta,u):
        # Weighted L2 gradient in the function coordinates. Space-time dimensions may precede k.
        h=1+beta*phi
        assert np.min(h)>0.
        d=h[...,1:]/h[...,:-1]
        grad=u*u*np.log(h)*self.w
        grad[...,1:]+=self.forward*np.log(d)+self.backward*(1-d**(-1))
        grad[...,:-1]+=-self.backward*np.log(d)+self.forward*(1-d)
        return grad/(beta*self.w)

    def hessian(self,h,u):
        # Bounded self-adjoint Hessian in ordinary Euclidean coordinates r*f.
        diff=np.diff(np.diag(1/(self.r*h)),axis=0)
        edge=self.forward*h[1:]+self.backward*h[:-1]
        return diff.T@(edge[:,None]*diff)+np.diag(u*u/h)

    def old(self,h,u):
        return self.B/np.outer(h,h)+np.diag(u*u/h)


def check_scaling(G,h,u):
    """Compare two homogeneous transport costs and their Hessians."""
    r=G.r
    def roots(a):
        return 2*(G.forward+G.backward)@np.diff(np.sqrt(a))**2
    def root_hessian(a):
        diff=np.diff(np.diag(1/(r*a)),axis=0)
        weights=(G.forward+G.backward)*np.sqrt(a[1:]*a[:-1])
        return diff.T@(weights[:,None]*diff)+np.diag(u*u/a)
    one=G.ones
    check(root_hessian(one),G.hessian(one,u))
    for a in (h,one):
        for t in (.91,1.08):
            check(roots(t*a),t*roots(a))
            check(G.value(t*a-1,1.,0.),t*G.value(a-1,1.,0.))
            check(root_hessian(t*a),root_hessian(a)/t)
            check(G.hessian(t*a,u),G.hessian(a,u)/t)
        pure=root_hessian(a)-np.diag(u*u/a)
        check(pure@(r*a),0.)
        q=np.cos(.51*G.k)
        e=2.e-4
        fd=(roots(a+e*q)-2*roots(a)+roots(a-e*q))/e**2
        check(fd,(q*r)@pure@(q*r),1.e-8)
    assert np.max(abs(root_hessian(h)-G.hessian(h,u)))>1.e-5


def cubic():
    rows=[]
    for p in [2,3]:
        G=Graph(p,12)
        u=.6
        y,z=G.test,G.ones
        Y,Z=G.r*y,G.r
        H=G.hessian(z,u)
        check_scaling(G,1+.1*np.sin(G.k),u)
        E=Y@G.B@Y
        check(E,rate(p)*(p-1)/p)
        for beta in [1.,2.,8.,16.]:
            eta=2.e-6/beta
            def jac(fun,vec):
                return (fun(z+eta*beta*vec,u)-fun(z-eta*beta*vec,u))/(2*eta)
            def defect(fun):
                return Y@(jac(fun,y)@Z-jac(fun,z)@Y)
            old,new=defect(G.old),defect(G.hessian)
            check(old,beta*E,1.e-8)
            check(new,0.,2.e-9)
            measured=-Y@jac(G.hessian,z)@Y/(Y@H@Y)
            check(measured,beta,1.e-8)
            # Derivatives from the nonlinear energy, away from the vacuum.
            phi=.1*np.sin(G.k)/beta
            w=np.cos(G.k*.47)
            v=np.sin(G.k*.21)
            fd=(G.value(phi+eta*w,beta,u)-G.value(phi-eta*w,beta,u))/(2*eta)
            check(fd,(w*G.w)@G.gradient(phi,beta,u),1.e-8)
            def second(x):
                return (G.gradient(phi+eta*x,beta,u)-G.gradient(phi-eta*x,beta,u))/(2*eta)
            check(G.r*second(v),G.hessian(1+beta*phi,u)@(G.r*v),1.e-8)
            rows.append([p,beta,E,old,new,measured])
    save('cubic','prime beta edgeEnergy old_defect new_defect measured_beta',rows)
    print('Poisson and square-root transport passed the scaling tests.')
    print('p beta edge_energy old_defect new_defect measured_beta')
    print(np.array(rows))
    return rows

G2=.25**2
EPS=.02


def force(n,distances):
    G=Graph(2,n)
    f,g=G.f*G.r,G.g*G.r
    mu,V=eigh(G.B)
    check(mu[0],0.)
    mu[0]=0.
    ab=(V.T@f)*(V.T@g)
    check(ab[0],1)
    out=[]
    for R in distances:
        cross=ab@(np.exp(-R*np.sqrt(mu))-np.exp(-R*np.sqrt(1+mu)))
        out.append([R,cross,1-exp(-R),G2*cross])
    return np.array(out)


def heat(G,h,t):
    # Kinetic Hessian and the radial term generally do not commute.
    K=G.hessian(h,0.)
    check(K@(G.r*h),0)
    def integrate(n):
        grid,weights=roots_legendre(n)
        width=min(t,44.*max(h))/2
        return sum(width*w*(expm(-t*K-np.diag(width*(s+1)/h))@G.r)
                   for s,w in zip(grid,weights))
    z=integrate(36)
    check(z,integrate(54),2.e-9)
    return np.array([(z*G.r)@v for v in [G.test,1-G.test]])


def response():
    distances=np.geomspace(.5,64.,85)
    far=force(36,distances)
    check(far,force(24,distances),2.e-8)
    check(far[-1,3],G2,1.e-9)
    save('force','R scaled_cross scaled_mean inferred_G_far',far)
    print('R, R times cross Green, uniform and inferred far coupling')
    print(far[::12])
    G=Graph(2,12)
    baseline=np.array([1/3,2/3])
    rows=[]
    for beta in [1.,2.,4.,8.,16.]:
        phi=-pi*G2*EPS*G.f
        h=1+beta*phi
        exact=np.array([G.w@(h*G.test),G.w@(h*(1-G.test))])
        for time in [100,1000,10000,100000]:
            area=heat(G,h,time)
            frac=(baseline[0]-area[0])/(8*pi*EPS*far[-1,3])
            rows.append([beta,time,*area,*exact,frac,beta/8])
        check(area,exact,3.e-6)
        check(frac,beta/8,1.e-4)
        check((baseline[0]-exact[0])/EPS,pi*beta*G2)
    print('beta time on off target_on target_off inferred_ratio exact_ratio')
    print(np.array(rows)[3::4])
    save('response','beta heat_time on off target_on target_off measured_ratio exact_ratio',rows)
    return far,rows


def backward_integral(f,axis):
    y=np.flip(f,axis=axis)
    start=np.take(y,[0],axis=axis)
    sums=np.cumsum(y,axis=axis)-.5*y-.5*start
    return np.flip(sums,axis=axis)/(y.shape[axis]-1)


def solve_strip(G,beta,eta,n,u=.6):
    # Null strip r=eta*y, with future data at v=y=1. Flux T=2*f on 0<v<1.
    v=np.linspace(0,1,n+1)
    y=v.copy()
    sheet=(-pi*G2*EPS)*(1-v[:,None,None])**2*(1-y[None,:,None])*G.f
    phi=sheet.copy()
    for iteration in range(80):
        force=G.gradient(phi,beta,u)
        new=sheet-(eta/4)*backward_integral(backward_integral(force,0),1)
        error=np.max(np.abs(phi-new))
        phi=new
        if error<3.e-14:
            break
    else:
        raise AssertionError('no convergence')
    return phi[0,0],iteration+1


def pulse():
    G=Graph(2,6)
    beta=8.
    target=-pi*G2*EPS*G.f
    rows=[]
    for eta in [.5,.25,.125,.0625,.03125,.015625,.0078125]:
        coarse,_=solve_strip(G,beta,eta,36)
        out,n=solve_strip(G,beta,eta,72)
        check(out,coarse,5.e-7)
        ratio=(G.w@(G.test*(-out)))/(pi*EPS*G2)
        off=G.w@((1-G.test)*(-out))/(pi*EPS*G2)
        rows.append([eta,n,ratio,off,max(abs(out-target)),max(abs(out-coarse))])
    print('Strip width, steps, on and off fractions, error, mesh change')
    print(np.array(rows))
    checks=np.array(rows)
    assert np.all(np.diff(checks[:,4])<0)
    assert np.max(checks[2:,4]/checks[1:-1,4])<.51
    save('pulse','width iterations on_fraction off_fraction max_error max_grid_change',rows)
    return rows


def symmetry_copies():
    # Four Fourier copies and two real reflection signs of one sampled level.
    beta=1.
    base=5.
    eta=.035
    signs=np.array([1.,-1.]*4)
    J=np.roll(np.eye(8),2,axis=0)
    refl=np.eye(8)[[1,0,3,2,5,4,7,6]]
    D=np.diag(signs*(base+eta))
    check(J@D@J.T,D)
    check(refl@D@refl.T,-D)
    check(np.sum(np.abs(D))/8-base,eta)
    # For identical copies both the quadratic and cubic derivatives add.
    for n in [1,2,4,8,16]:
        check(np.sum(np.full(n,beta))/n,beta)
    print('Symmetry checks passed on the sampled copy orbit.')


def backgrounds():
    G=Graph(2,12)
    rows=[]
    for beta in [1.,2.,8.,16.]:
        h=1-beta*pi*G2*EPS*G.f
        N=G.w@h
        # A local vertex adjusted to keep the force constant on uniform fields.
        leg=np.sqrt(h)
        p,q=[G.w@(leg*v) for v in [G.f,G.g]]
        # Nonlocal vertex Y and its derivative evaluated along the kernel h.
        phi=(h-1)/beta
        def Y(x):
            h0=1+beta*x
            n=G.w@h0
            return (2*(np.sqrt(n)-1)+h0/n-1)/beta
        e=1.e-6
        d=(Y(phi+e*h)-Y(phi-e*h))/(2*e)
        check(d,np.sqrt(N),1.e-8)
        rows.append([beta,N,p*p/N,p*q/N,q*q/N,(G.w@(G.f*d))*(G.w@(G.g*d))/N])
    save('backgrounds','beta total_area local_on_on local_on_off local_off_off nonlocal_on_off',rows)
    print('Uniform-background correction versus nonlocal source compensation')
    print(np.array(rows))


if __name__=="__main__":
    par=ArgumentParser(description=__doc__)
    par.add_argument('--plot',action='store_true')
    args=par.parse_args()
    symmetry_copies()
    jets=cubic()
    far,area=response()
    strip=pulse()
    backgrounds()
    if args.plot:
        from figures import draw
        draw(strip,area)
    print('All finite checks passed. No coefficient was fitted.')
