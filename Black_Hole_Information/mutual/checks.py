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


import numpy as np
from scipy.linalg import eigh


def close(x,y,tol=1e-12):
    require(abs(x-y)<=tol*max(1e-30,abs(x),abs(y)),(x,y))


def restricted_cell():
    # E=(1/4,8/27], y in 24 Zhat. F=(1/2,2/3], y in 2 Zhat.
    t=Q(3,2)
    for low,high,b,marks in [(Q(1,4),1/t**3,24,[Q(1),t,t**2,t**3,Q(2),Q(3)]),
                             (Q(1,2),1/t,2,[Q(1),t])]:
        require(high<=t*low,'disjoint tower')
        for r in marks:
            level=math.ceil(1/(r*low))-1
            require(high*r<=1 and (r*b)%old.lc[level]==0,'source rectangle')
    V,Z=[float(sum(I)/2) for I in (old.V,old.Z)]
    p=math.log(32/27)/(24*Z)
    h=1/(12*V)
    lam=float(sum(response(t)[1])/2)
    t=float(t)
    # The three labels are A, the internal trace slot and B.
    S=np.diag(np.ones(3),-1)
    T=np.diag(np.ones(1),-1)
    X=S@S@S
    kron=lambda a,b,c: np.kron(np.kron(a,b),c)
    J=kron(S,T,(S@S).T)
    K=kron((S@S).T,T,S)
    M=kron(X,np.eye(2),X.T)
    G=lam*(J+J.T)
    R=lam*(K+K.T)
    H=G+R
    weights=p*t**(-np.arange(4,dtype=float))
    law=kron(weights,[h,h],weights)
    p0=p*p*h/t**3
    peak=p0*(t+1/t-2)/2
    s0=math.pi/(math.sqrt(8)*lam)
    def comm(A,B):
        return A@B-B@A
    def mean(Y):
        return np.diag(Y)@law
    def expect(A,s):
        v,U=eigh(A)
        W=(U*np.exp(1j*v*s))@U.T
        return mean(W@M@W.conj().T)
    expected=p0*lam**2*(t+1/t-2)
    close(-mean(comm(G,comm(R,M))),expected)
    close(-mean(comm(R,comm(G,M))),expected)
    close(-mean(comm(H,comm(H,M)))/2,expected)
    rows=[]
    for s in [8.,s0]+[j*s0/16 for j in range(1,32)]:
        exact=peak*math.sin(math.sqrt(2)*lam*s)**2
        z=expect(H,s)
        close(z,exact,3.e-10)
        control=expect(G,s)
        require(abs(control)<1.e-17,'fixed roles')
        rows.append([f'{s:.10f}',shape(exact),shape(z.real),shape(abs(control))])
    save('tower','strength formula matrix fixed_role_abs',rows)
    print(f'32-state tower. Occupation {sum(law):.10g}, response at 8 {rows[0][1]}, '
          f'peak {peak:.10g} at {s0:.9f}.')
    return peak


def kappa(q):
    return math.log(float(q))/(2*math.pi)


def phase(k,lam):
    return (lam-1j*k)/(lam+1j*k)


def path_test(peak):
    T=Q(27,8)
    rows=[]
    w,err=estimator(6)
    L=float((response(Q(3,2))[-1][0]-err)/sum(map(abs,w)))
    for d in [2,3]:
        for lam in [.51,.6,1.,2.,4.]:
            x=kappa(T/d)/lam
            y=kappa(d)/lam
            diff=phase(kappa(T/d),lam)*phase(kappa(d),lam)/phase(kappa(T),lam)
            gap=2*abs(x*y*(x+y))/math.sqrt((1+x*x)*(1+y*y)*(1+(x+y)**2))
            close(abs(diff-1),gap,2.e-10)
            require(0<diff.real<1 and diff.imag<0,'oriented path')
            rows.append([d,str(T/d),lam,*[shape(v) for v in
                (gap,abs(diff.imag),L*abs(diff.imag),peak*abs(diff.imag))]])
    save('phase','first second lambda distance sine weighted_signal peak_signal',rows)
    print('Ten nonzero localized-filter phase defects. The second quadrature has one sign.')


def product_scaling():
    # With the same output grading, two sums have covariance of order one.
    # For a split trial on A at ratio T, both A factors must meet B in its replica.
    t=Q(3,2)
    T=t**3
    for d in [Q(2),Q(3)]:
        labels=[T/d,d,1/T]
        for mask in range(1,7):
            require(math.prod(x for j,x in enumerate(labels) if mask>>j&1)!=1,
                    'proper subset would give a separate term')
    print('Both three-factor trials require a single common replica.')


def direct_pair():
    # F uses the trace weights of G and the two opposite single-arm steps.
    E=Q()
    for a in range(2,33):
        for b in range(1,a):
            if math.gcd(a,b)==1:
                t=Q(a,b)
                h,u,_=old.mass(t)
                lam=h[1]**2*old.mass(t*t)[0][1]
                E+=lam**2*h[1]*u[1]*(1+1/t)
    E+=2/(7*old.V[0]**7*32**7)
    print('Opposite-pair second moment < '+outward(E,False))
    require(E<Q('6.75e-6'),'pair energy')
    E=Q('6.75e-6')
    B=Q('.027')
    def sqrtup(x):
        return Q(1+math.isqrt(x.numerator*10**48//x.denominator),10**24)
    rows=[]
    for T in [Q(3,2),Q(4,3)]:
        lam=response(T)[1]
        for r in [Q(1),Q(2),Q(5,2),Q(3),Q(6,5)]:
            h,u,_=old.mass(T,r)
            p=mul(h,u)
            first=8*lam[0]*(1-1/T)*p[0]
            outer=(T-1)*sqrtup(E*p[1]/T)*B**2
            # After the cubic term, bound 2^n-2 by 2^n for n>=5.
            rem=(8**3*(outer+6*E*B)/6+
                 8**5*B**2*(outer+32*E*B)/120/(1-(16*B)**2/42))
            lower=max(Q(),first-rem)
            if T==Q(3,2) and r==2:
                require(lower>Q('.0005'),'full strength main split')
                print('At 8, t=3/2 and first step 2: imaginary magnitude > '+outward(lower,True))
            if T==Q(4,3) and r==1:
                require(lower>Q('.000078'),'second anchor')
            rows.append([str(T),str(r),str(T/r),outward(first,True),outward(rem,False),
                         outward(lower,True) if lower else '0'])
    save('pair','total first second linear_lower remainder_upper guaranteed',rows)
    print('Probability of the trace filter %.10f'%float(sum(old.V)/sum(old.Z)))


def var_defect():
    # Compare the first three moments of f and eta after a common past-only filter.
    rows=[]
    import scipy.integrate as si
    for lam in [.51,.6,1.,2.,4.]:
        h=lambda n:(lam-n)/(lam+n)
        nums=[]
        for a in (1.,.75):
            # Divide by the original pulse integral, so the bare density integrates to one.
            f=lambda u:30*(u-a)**2*(a+1-u)**2
            def c(u):
                return 2*lam*u**lam*si.quad(lambda v:f(v)/v**(1+lam),max(a,u),a+1)[0]
            area=[]
            for j in range(3):
                orig=si.quad(lambda u:u**j*f(u),a,a+1)[0]
                n=c(a)*a**(j+1)/(lam+j+1)+si.quad(lambda u:u**j*(c(u)-f(u)),a,a+1)[0]
                require(abs(n-h(j+1)*orig)<3.e-12,'moment transfer')
                area.append(n)
            nums.append(area[0]*area[2]-area[1]**2)
        defect=-(11/16)*8*lam/((lam+1)*(lam+3)*(lam+2)**2)
        close(nums[0]-nums[1],defect,1.e-11)
        rows.append([lam,*[f'{x:.11f}' for x in (*nums,defect)]])
    save('moments','lambda f_invariant eta_invariant defect',rows)
    print('30 real moments. Common phase changes translation invariant in every test.')


def sparse_test():
    rows=[]
    for L in (16,32,64,128,256,512,1024):
        # Fundamental phase changes only above sqrt(L).
        count=fixed=0
        power=0.
        for den in range(1,L+1):
            for num in range(den+1,L+1):
                if math.gcd(num,den)!=1 or num>4*den:
                    continue
                count+=1
                if num*num<=L:
                    fixed+=1
                else:
                    power+=abs(1-phase(kappa(num/den),.51))**2
        rows.append([L,count,fixed,shape(math.sqrt(power/count))])
    save('heights','height labels untouched rms_phase_change',rows)
    print('Height 1024: '+str(rows[-1][2])+' untouched labels among '+str(rows[-1][1])+
          ', RMS phase change '+rows[-1][-1]+'.')


def contact_kernel():
    # Two physically separated smooth-in-the-interior probes.
    from scipy.integrate import quad
    def integral(fun,a,b):
        return sum(v*quad(lambda u:part(fun(u)),a,b,epsabs=2.e-13)[0]
                   for v,part in [(1,np.real),(1j,np.imag)])
    def f(u,a):
        return 30*(u-a)**2*(a+1-u)**2
    def moment(z,a):
        return integral(lambda u:f(u,a)*u**(z-1),a,a+1)
    rows=[]
    for lam in [.51,1.,2.,4.]:
        A=2*lam*moment(-lam,1.)
        B=2*lam*moment(-lam,3.)
        def transformed(u):
            return 2*lam*u**lam*integral(
                lambda z:f(z,1.)*z**(-lam-1),u,2.)-f(u,1.)
        for d in [1,2,3,5,17]:
            k=kappa(d)
            pred=B*1j*k/(2*lam-1j*k)*moment(lam-1j*k,1.)
            value=A*B/(2*lam-1j*k)+B*integral(lambda u:
                transformed(u)*u**(lam-1j*k-1),1.,2.)
            require(abs(value-pred)<1.e-12,'filtered contact')
            if d==2:
                require(abs(pred)>0,'nonvanishing')
            rows.append([lam,d,shape(abs(pred)),shape(abs(value)),shape(abs(pred-value))])
    save('support','lambda shift formula direct error',rows)
    print('Twenty tests with disjoint initial smears. Shift 2 at lambda=1: '+rows[6][2])


def shift_quadrature():
    # Unitary Fourier sign + for log position. The chosen spectral profiles are triangular.
    # The cross integral is a real cubic spline, evaluable on the full frequency line.
    from scipy.integrate import quad
    s=kappa(2)
    w=.18
    def g(k):
        return max(0,1-abs(k)/w)
    exact=quad(lambda x:g(x)*g(x+s),-w,w,
               points=[-s,0,w-s])[0]
    require(abs(exact-(2*w/3-s*s/w+s**3/(2*w*w)))<2.e-15,'triangle integral')
    rows=[]
    for L in (12,24,48,96,192,384,768):
        M=0
        vals=[]
        for a in range(2,L+1):
            b=np.arange(1,a,dtype=float)
            b=b[np.gcd(a,b.astype(int))==1]
            M+=len(b)
            q=a/b
            k=np.log(q)/(2*math.pi)
            for sign in (1,-1):
                test=np.maximum(0,1-k/w)*np.maximum(0,1-np.abs(sign*k+s)/w)
                # Total 1 has no off-diagonal signal. Its single point can be dropped.
                if sign==-1:
                    test[q==2]=0
                vals.append(float(np.sum(q*test)))
        z=math.fsum(vals)/(2*math.pi*M)
        rows.append([L,2*M,shape(z),shape(exact),shape(abs(z-exact))])
    require(abs(z-exact)<.0001,'quadrature')
    save('shift','height labels sum limit abs_error',rows)
    print('Rational-shift sum at height 768: '+rows[-1][2]+', continuum '+shape(exact)+'.')



def direct_matrix_control():
    # A finite partial-shift graph is an independent algebra/sign check, not Haar integration.
    from scipy.linalg import expm
    labels=[2,3,4,5,6,8,9,12]
    n=len(labels)
    tau=np.full(n,1./n)
    psi=1./np.array(labels)
    psi/=psi.sum()
    def W(q):
        return np.array([[float(i==q*j) for j in labels] for i in labels])
    ratios=sorted({Q(i,j) for i in labels for j in labels if i>j})
    L={q:old.midpoint(old.mass(q)[0])**2*old.midpoint(old.mass(q*q)[0]) for q in ratios}
    A=sum(L[q]*np.kron(W(q),W(q).T) for q in ratios)
    F=A+A.T
    U=expm(8j*F)
    mixed=np.kron(tau,psi)
    same=np.kron(psi,psi)
    require(np.linalg.norm(U@np.diag(same)@U.conj().T-np.diag(same))<1.e-13,
            'matched arithmetic state must be stationary')
    count=0
    for T in (Q(3,2),Q(4,3)):
        for r in (Q(2),Q(3),Q(5,2),Q(6,5)):
            v=W(T/r)@W(r)
            if not np.any(v):
                continue
            require(np.array_equal(v,W(T)@W(r).T@W(r)),'matched domain')
            P=np.diag(v.T@v)
            X=np.kron(v,v.T)
            slope=mixed@np.diag(F@X-X@F)
            close(slope,-L[T]*(1-1/float(T))*(P@tau)*(P@psi))
            def corr(Y):
                return mixed@np.diag(U@Y@U.conj().T)
            measured=np.kron(phase(kappa(T/r),1.)*W(T/r)@(
                phase(kappa(r),1.)*W(r)),(phase(kappa(T),1.)*v).conj().T)
            close(corr(measured)/corr(X),phase(kappa(T/r),1.)*phase(kappa(r),1.)/
                  phase(kappa(T),1.))
            count+=1
    require(count>=4,'matrix coverage')
    print(f'64-state opposite-pair control. Matched stationarity, {count} slopes and route ratios passed.')

if __name__=='__main__':
    window_test()
    norm_bound()
    interpolation()
    path_test(restricted_cell())
    product_scaling()
    direct_pair()
    var_defect()
    sparse_test()
    contact_kernel()
    shift_quadrature()
    direct_matrix_control()
