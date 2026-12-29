"""Finite checks for an unchanged arithmetic phase reference. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, gcd, lcm, log, pi, sqrt, exp, sin, cos, log1p, expm1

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
    for k in range(1,48,2):
        t+=2*S*a//(k*b)
        a*=x*x
        b*=y*y
    assert 18*S < 8*49*3**49
    return t,t+25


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


def reference():
    """Arithmetic weights and a lower enclosure for the invariant mass."""
    z0,z1=psi_raw(1,1)
    p0,p1=logbox(3,4)
    lower=Q(p0,3*z1)
    upper=Q(p1,3*z0)
    mlo,mhi=Q(8,9)*lower**2,Q(8,9)*upper**2
    # zeta(2) is at most its sum to 200 plus 1/200.
    zeta_hi=sum(Q(1,j*j) for j in range(1,201))+Q(1,200)
    certified=mlo/(4*Q(V1,S)*zeta_hi)
    assert certified>Q(219,100000)
    # Separate enumeration of the two cells with one common test for integrality.
    source=0
    image=0
    for j in (2,3):
        div=lcm(4,L[j])
        tmin,tmax=max(Q(1,j+1),Q(1,4)),min(Q(1,j),Q(4,9))
        assert Q(1,2) < tmin*Q(9,4) < tmax*Q(9,4) <= 1
        source+=log(tmax/tmin)/div
        image+=log(tmax/tmin)/(div*9//4)
    assert abs(source-log(4/3)/3)<1.e-15
    assert abs(image-4*source/9)<1.e-15
    m0=float((mlo+mhi)/2)
    kl=m0/(4*(V0+V1)/(2*S)*(pi*pi/6))
    assert kl>float(certified)
    print(f'Full reference mass {m0:.12g}, isolated witness {kl:.12g}')
    print(f'Isolated mass greater than {int(certified*10**8)*1.e-8:.8f}')
    rows=[]
    for n in range(0,5001,10):
        rows.append((n,-expm1(n*log1p(-kl)),-expm1(n*log1p(-m0))))
    save('availability','extra_triples isolated_lower_estimate first_order',rows)
    for n in (100,1000,2500,5000):
        print(f'{n:4} spare records, availability at least (approx.) {rows[n//10][1]:.9f}')
    return m0,kl


def fields(m0,kl):
    lam,delta=arithmetic()
    lam2=sum(weight(2,1))/(4*D)
    N=seed(48,256)[5]
    d=log(1.5)
    print(f'lambda2 {lam2:.12g}, lambda3/2 {lam:.12g}, delta {delta:.12g}, N {N:.12g}')
    def integrate(order,g):
        x,w=np.polynomial.legendre.leggauss(order)
        v=d*(x+1)/2
        r=v[:,None]-v
        prob=w[:,None]*w*np.exp(v)*d/2
        assert abs(prob.sum()-1)<1.e-13
        assert np.allclose(prob.T,np.exp(r)*prob,rtol=1.e-12,atol=0)
        odd=np.sin(r*log(2))
        a=g*lam
        l=np.sin(r*d)
        res=[]
        for theta in (a*l,16*a**5*l**3):
            f=exp(-(1+2*N)/8)*np.sin(np.sin(theta))
            base=-2*delta*lam2*np.sum(prob*odd*f)
            pair=delta*lam2*np.sum(prob*odd*f*f)
            # Independently pair positive and negative differences.
            half=r>0
            paired=-delta*lam2*np.sum((prob*odd*f*f*np.expm1(r))[half])
            assert base<0 and pair<0 and abs(pair/paired-1)<1.e-11
            res.append([base,pair,m0*pair,kl*pair,kl*base])
        return np.asarray(res)
    rows=[]
    for g in (1.,.5,.25,.125,.0625,.03125):
        vals=integrate(48,g)
        assert np.max(abs(integrate(24,g)/vals-1))<1.e-10
        for i,v in zip((1,5),vals):
            rows.append((i,g,*[f'{a:.13g}' for a in v]))
            if g==1:
                print(f'Turn {i}, full slope {v[0]:.8g}, pair per available reference {v[1]:.8g}')
                print(f'  Finite pair {v[2]:.8g}, isolated witness pair {v[3]:.8g}, reflection witness {v[4]:.8g}')
    assert abs(float(rows[0][2])/(-3.43246e-12)-1)<2.e-6
    assert abs(float(rows[1][2])/(-5.86557e-22)-1)<2.e-6
    save('response','order gain original pair_per_reference finite_pair witness_pair witness_reflections',rows)


def check(a,b):
    np.testing.assert_allclose(a,b,atol=3.e-13,rtol=0)


def matrices():
    """Use field first, then signal and reference in ordinary binary order."""
    kron=np.kron
    I=np.eye(2)
    X=I[::-1]
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1.,-1.])
    C=np.eye(4)[[0,1,3,2]]
    swap=np.eye(4)[[0,2,1,3]]
    C8=kron(I,C)
    S8=kron(I,swap)
    eye=np.eye(4)
    sigma=(I-Z/3)/2
    base=kron(sigma,I/2)
    check(C@base@C,base)
    assert np.max(abs(swap@base@swap-base))>0.15
    check(C@kron(X,X)@C,kron(X,I))
    check(C@kron(Y,X)@C,kron(Y,I))

    def contact(obs,V):
        return kron(I,(eye+obs)/2)+kron(V,(eye-obs)/2)

    def second(A):
        return S8@A@S8

    def paired(A):
        return C8@second(A)@A@C8

    def reflection(t):
        return cos(t)*Z+sin(t)*X

    def redS(A):
        return np.einsum('ajbj->ab',A.reshape(2,2,2,2))

    def redR(A):
        return np.einsum('iaib->ab',A.reshape(2,2,2,2))

    rows=[]
    odd=np.diag([0.,1.,1.,0.])
    first1=kron(I,(I-Z)/2)
    for j in range(-16,17):
        t=pi*j/16
        R=reflection(t)
        rot=R@Z
        phase=cos(t)*X+sin(t)*Y
        check(odd@kron(phase,phase),odd@kron(X,X))
        trial=paired(contact(kron(phase,I),R))
        target=contact(kron(X,I),R)
        check(trial@kron(I,first1),target@kron(I,first1))
        # Field, signal, reference and clean protected flag, in that order.
        def perm(changed):
            return np.eye(16)[:,[changed(i) for i in range(16)]]
        copy=perm(lambda i: i^((i>>1)&1))
        flip=perm(lambda i: i if i&1 else i^4)
        encode=flip@kron(C8,I)@copy
        A=contact(kron(phase,I),R)
        protected=encode.T@kron(second(A)@A,I)@encode
        check(protected[:,::2],kron(target,I)[:,::2])
        P=cos(.27)*I+1j*sin(.27)*phase
        state=P@sigma@P.conj().T
        input_pair=kron(state,I/2)
        enc=C@input_pair@C
        check(redS(enc),np.diag(np.diag(state)))
        check(redR(enc),I/2)
        mean=np.trace(state@X).real
        passive=common=reset=0.
        for h in (-1,1):
            A=contact(kron(h*X,I),R)
            check(second(A),contact(kron(I,h*X),R))
            check(paired(A),contact(kron(X,I),R))
            check(paired(A)@paired(contact(kron(h*X,I),Z)),contact(kron(X,I),rot))
            for a in (-1,1):
                for b in (-1,1):
                    Pab=kron(I+a*h*X,I+b*h*X)/4
                    check(np.trace(enc@Pab),(1+a*b*mean)/4)
            passive+=np.trace(input_pair@kron(h*X,I)).real/2
            common+=np.trace(enc@kron(h*X,h*X)).real/2
            for k in (-1,1):
                reset+=np.trace(enc@kron(h*X,k*X)).real/4
        check([passive,common,reset],[0,mean,0])
        rows.append((j,*[f'{u:.13g}' for u in (mean,passive,common,reset)]))
    save('labels','angle_pi_over_16 original passive shared reset',rows)
    print('33 pulse phases, 66 binary reflection pairs and 33 continuous phases with and without a flag passed')


def modular():
    """Check modular cancellation and stability in noncommuting finite circuits."""
    rng=np.random.default_rng(8847)
    I=np.eye(2)
    X=I[::-1]
    Z=np.diag([1.,-1.])
    A=np.kron(X,I)
    M=np.kron(Z,I)
    D=np.kron(np.diag([1.,0.]),A/2)
    SW=np.eye(4)[[0,2,1,3]]
    vals=[]

    def unitary():
        return np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]

    for trial in range(24):
        controls=[]
        for i in range(4):
            L=np.zeros((4,4),complex)
            L[:2,:2]=unitary()
            L[2:,2:]=unitary()
            controls.append((L,unitary()))
        for eps in (0.,.001,.1,1.):
            step=cos(eps)*np.eye(4)+1j*sin(eps)*SW
            plus=np.eye(8)
            minus=np.eye(8)
            bound=np.linalg.norm(M@step-step@M,2)
            for i,(L,F) in enumerate(controls):
                gate=np.kron(I,(step@L if i==1 else L))
                plus=(np.kron(I,(np.eye(4)+A)/2)+np.kron(F,(np.eye(4)-A)/2))@gate@plus
                minus=(np.kron(I,(np.eye(4)-A)/2)+np.kron(F,(np.eye(4)+A)/2))@gate@minus
            field=(plus@D@plus.conj().T+minus@D@minus.conj().T)/2
            avg=np.einsum('ajbj->ab',field.reshape(2,4,2,4))
            ratio=np.linalg.norm(avg,'nuc')/np.linalg.norm(D,'nuc')
            assert ratio<=bound+1.e-13
            vals.append((trial,eps,f'{ratio:.9g}' if eps else 0,f'{bound:.9g}'))
    assert max(float(v[2]) for v in vals)>.01
    save('modular','circuit swap_angle retained_norm_ratio commutator_bound',vals)
    print('24 modular circuits cancel, 72 perturbed circuits satisfy the norm estimate')


def replicas():
    """Check the mixed symmetry sector and its probability from joint marks."""
    def mass(a,b):
        z0,z1=psi_raw(1,1)
        return [Q(psi_raw(a,b)[i]*volume(a,b)[i]*psi_raw(a*a,b*b)[i]*b*b,
                  Z*Z*V*a*a) for i,(V,Z) in enumerate(((V1,z1),(V0,z0)))]
    assert mass(3,2)[0]>Q('0.00626382')
    assert mass(9,4)[1]<Q('0.000002336')
    p=Q('0.00626382')-Q(3,2)*Q('0.000002336')
    assert Q(15,2)*p**3>Q('0.00000184')
    I=np.eye(8)
    A12=I.reshape(2,2,2,8).swapaxes(0,1).reshape(8,8)
    A23=I.reshape(2,2,2,8).swapaxes(1,2).reshape(8,8)
    E=I-(I+A12+A23+A12@A23+A23@A12+A12@A23@A12)/6
    Z=E@A12
    X=2*(E@A23+.5*Z)/sqrt(3)
    Y=1j*X@Z
    check(E@E,E)
    check(E.trace(),4)
    check(X@Z+Z@X,0)
    for Pauli in (X,Y,Z):
        check(Pauli@Pauli,E)
    rng=np.random.default_rng(1236)
    for j in range(100):
        B=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        if j%10==0:
            B[:,1]=0
        A=B@B.conj().T
        A*=rng.random()/A.trace().real
        H=E@np.kron(A,np.kron(A,A))@E
        check(H.trace(),2*np.linalg.det(A)*A.trace())
        for Pauli in (X,Y,Z):
            check(H@Pauli,Pauli@H)
            check(np.trace(Pauli@H),0)
    print('100 identical product inputs give the permutation weight and commute with all three label axes')


def ranks():
    rows=[]
    for m in range(1,257):
        d=2**m
        sizes=[comb(m,k) for k in range(m+1)]
        matched=sum(min(a,b) for a,b in zip(sizes,sizes[1:]))
        assert matched==d-comb(m,m//2)
        if m<=8:
            # Build a saturating permutation, then actually average the phase.
            q=np.asarray([i.bit_count() for i in range(d)])
            groups=[np.flatnonzero(q==k) for k in range(m+1)]
            W=np.zeros((d,d))
            for left,right in zip(groups[1:],groups):
                k=min(len(left),len(right))
                W[left[:k],right[:k]]=1.
            W[np.flatnonzero(W.sum(1)==0),np.flatnonzero(W.sum(0)==0)]=1.
            assert np.array_equal(W@W.T,np.eye(d))
            freq=q[:,None]-q[None,:]-1
            B=sum(np.exp(2j*pi*t*freq/(m+2))*W for t in range(m+2))/(m+2)
            check(B,W*(freq==0))
            assert abs(np.linalg.norm(B,'nuc')-matched)<1.e-10
            assert abs(np.linalg.norm(B,'fro')**2-matched)<1.e-10
        rows.append((m,d,matched,f'{matched/d:.12g}'))
    save('ranks','labels dimension matched fraction',rows)
    print('256 binomial rank identities, explicit permutations and phase averages for m = 1 to 8')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    fields(*reference())
    matrices()
    modular()
    replicas()
    ranks()
    if args.plot:
        from figures import draw
        draw()
