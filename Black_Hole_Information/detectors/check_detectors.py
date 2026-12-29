"""Reproduce detection, spectral support and affine geometry checks."""
import argparse
import csv
from fractions import Fraction
from math import exp, gcd, lcm, log, log1p, pi, sqrt
import numpy as np
from numpy.testing import assert_allclose
from scipy.special import roots_legendre


def check(a, b, tol=3.e-11):
    assert_allclose(a, b, rtol=tol, atol=tol)


def save(name, columns, rows):
    with open(name+'.csv', 'w', newline='') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def shell(j, u):
    h = 1-u
    return log1p(1/j) if not h else -j**(-h)*np.expm1(-h*log1p(1/j))/h


lc = [1]
for j in range(1, 129):
    lc.append(lcm(lc[-1], j))


def window(u, limit=100):
    return sum(shell(j, u)/lc[j] for j in range(1, limit+1))


Z, V = window(1), window(0)
p, t = shell(2, 1)/(2*Z), shell(2, 0)/(2*V)
r = log(6/5)/log(3/2)


def contact():
    # Prefix codes 0 = low, 1 = high, 2 = unused.
    check([Z, V], [window(1, 72), window(0, 72)])
    rows = []
    for u in np.linspace(.5, 1., 11):
        c = shell(4, u)/(12*window(u))
        states = np.array([[p, p/2, 1-1.5*p], [t, t, 1-2*t],
                           [c, c*4**(-u), 1-c*(1+4**(-u))]])
        dist = np.kron(np.kron(*states[:2]), states[2])
        a, b = 1, 12
        for theta in (pi/8, pi/4, pi/2):
            U = np.eye(27)
            U[a,a] = U[b,b] = np.cos(theta)
            U[b,a], U[a,b] = np.sin(theta), -np.sin(theta)
            W = U - np.eye(27)
            S = W.T @ W / (2*(1-np.cos(theta)))
            A = np.einsum('ihcjhc,h,c->ij', S.reshape((3,)*6), *states[1:])
            check(A, np.diag([t*c*4**(-u), t*c, 0.]))
            mass = (U**2 @ dist).reshape(3, 3, 3).sum(axis=(1,2))
            gain = p*t*c*(4**(-u)-.5)*np.sin(theta)**2
            check(mass, [p-gain,p/2+gain,1-1.5*p])
            rows.append([u, theta, A[0,0], A[1,1], p, mass[0], p*r, r*mass[0]])
    save('contact','exponent angle low_slice high_slice low_before low_after bin_before bin_after',rows)
    print('33 exchange checks. Fraction %.10f  bin %.10f to %.10f  slope %.10g' %
          (r, p*r, rows[-1][-1], r*p*t*shell(4,.5)/(12*window(.5))*log(2)))
    return rows


def finite():
    # A finite ratio graph for checking algebraic identities. Its weights are
    # not the Haar probabilities of an arithmetic corner.
    labels = [2, 3, 4, 6, 7, 8]
    n = len(labels)
    ratios = sorted(set(Fraction(i, j) for i in labels for j in labels if i>j))
    L = np.array(labels)
    w = 1./L
    w /= w.sum()
    tau = np.ones(n)/n
    aux = w*w/(w@w)
    freqs = np.log(L[None,:]/L[:,None])
    W = {}
    total = np.zeros((n**3,n**3))
    for q in ratios:
        v = (L[:,None]*q.denominator == L[None,:]*q.numerator).astype(float)
        # Squared labels on leg three give exactly the q^2 compressed shift.
        W[q] = np.kron(np.kron(v,v), v.T)
        m = np.trace(W[q].T@W[q])/n**3
        total += m*(W[q]+W[q].T)
    rows = []
    for q in ratios:
        where = np.isclose(freqs, -log(q), atol=1.e-12, rtol=0)
        part = total*np.kron(where, np.ones((n*n,n*n)))
        m = np.trace(W[q].T@W[q])/n**3
        check(part/m,W[q])
        square = part.T@part
        A = np.einsum('ihcjhc,h,c->ij', square.reshape((n,)*6), tau, aux)
        expected = where.any(axis=0)
        check(A.diagonal()>0,expected)
        both = expected & where.any(axis=1)
        B = (part+part.T)@(part+part.T)
        joint = np.einsum('ihcjhc,h,c->ij', B.reshape((n,)*6), tau, aux)
        check(joint, np.diag(m*m*(np.sum(tau[expected])*np.sum(aux[expected]))*
                        (expected.astype(float)/float(q)**2+where.any(axis=1))))
        rows.append([str(q),log(q),m,int(expected.sum()),int(both.sum()),A.max()])
    assert any(s[4] for s in rows)
    save('frequencies','q log_q coefficient sources overlap slice_norm',rows)
    print('%d nonzero rational frequencies checked on a 216-dimensional graph.'%len(ratios))


def primes(N):
    table = np.ones(N+1,bool)
    table[:2] = False
    for k in range(2,int(sqrt(N))+1):
        if table[k]:
            table[k*k::k] = False
    return np.flatnonzero(table)


def prime_sets():
    qs = primes(2000000)
    rows = []
    sets = [qs,qs[qs%4==1],qs[np.arange(1,int(sqrt(len(qs)))+1)**2-1]]
    for B in np.unique(np.geomspace(4,2000000,121).astype(int)):
        vals = [exp(np.log1p(-1./s[s<=B]).sum()) for s in sets]
        rows.append([B,*vals,vals[0]*log(B)])
    save('primes','cap all one_mod_four square_indices scaled_all',rows)
    print('%d primes. Top-shell unit fractions at 2 million %.8f %.8f %.8f'%(
          len(qs),*rows[-1][1:4]))
    return rows


def D_law(B):
    """Haar law of gcd(y, L_B). The list includes each possible divisor once."""
    law = [(1, 1.)]
    for p0 in primes(B):
        prime = int(p0)
        factors = []
        term = 1
        while term*prime <= B:
            factors.append((term, (1-1/prime)/term))
            term *= prime
        factors.append((term, 1/term))
        law = [(d*f, w*t) for d,w in law for f,t in factors]
    check(sum(w for d,w in law), 1.)
    return law


def integer_end(n):
    j = 2
    while n%j==0:
        j += 1
    return j


def enumerate_window(B):
    law = D_law(B)
    mass = L1 = L2 = 0.
    intervals = 0
    # For r=1/x < B, keep all feasible fractions below the first missing shell.
    for n,w in law:
        end = min(B,integer_end(n))
        cuts = [1.,float(end)]
        for b in range(1,B):
            if n%b:
                continue
            cuts.extend(a/b for a in range(b+1,min(end*b,B+1)) if gcd(a,b)==1)
        cuts.sort()
        intervals += len(cuts)-1
        for x,y in zip(cuts,cuts[1:]):
            u = log(y/x)
            mass += w*u
            L1 += w*u*u/2
            L2 += w*u**3/3
    for j in range(B,101):
        mass += shell(j,1)/lc[j]
        L1 += (log((j+1)/B)**2-log(j/B)**2)/(2*lc[j])
        L2 += (log((j+1)/B)**3-log(j/B)**3)/(3*lc[j])
    check(mass,Z,3.e-10)
    M = dict(law)[1]
    return [B,len(law),intervals,M,L1/Z,L2/Z,L1/Z/M,L2/Z/M,M*log(2)**3/(12*Z)]


def windows():
    rows = [enumerate_window(B) for B in range(2,33)]
    assert all(a[4]>=b[4] and a[5]>=b[5] for a,b in zip(rows,rows[1:]))
    assert all(x[5]>=x[-1] for x in rows)
    save('windows','B divisors intervals M mean_abs mean_sq abs_over_M sq_over_M sq_lower',rows)
    print('31 exact partitions. B=32, %d divisors and %d intervals, abs %.9g  sq %.9g' %
          (rows[-1][1],rows[-1][2],rows[-1][4],rows[-1][5]))
    return rows


def coefficients(N=250000):
    ds = np.arange(1,N+1)
    stop = ds*np.array([integer_end(i) for i in range(1,N+1)])
    logwidth = np.log1p(1./np.arange(1,stop.max()))
    rows = []
    for s in (1,2):
        accum = np.r_[np.cumsum((logwidth**(s+1))[::-1])[::-1],0.]
        weight = (accum[ds-1]-accum[stop-1])/(ds*Z*(s+1))
        for cut in (1,10,100,1000,10000,100000,N):
            a = weight[:cut].sum()
            rest = cut**(-s)/(s*Z)  # log ratio <= 1/n for all x. See the manuscript.
            rows.append([s,cut,a,rest,exp(-np.euler_gamma)*a])
        print('s=%d C_partial %.12f  truncation <= %.3g  log coefficient %.10f'%
              (s,a,rest,rows[-1][-1]))
    save('constant','moment cutoff partial tail_upper log_partial',rows)
    return rows


def grid(cut):
    nodes, weight = roots_legendre(16)
    x = (np.arange(cut)[:,None]+(1+nodes)/2).ravel()
    return x, np.tile(weight/2,cut)/x


def envelope(x):
    # Fourier transform of sin^4(pi*v) cos(16*pi*v) centered at v=1/2.
    shifts = np.array([*range(6,11), *range(-10,-5)])
    coeff = np.tile([1.,4.,6.,4.,1.],2)/32
    u = x[:,None] + shifts
    sinc = np.sinc(u)
    deriv = (np.cos(pi*u)-sinc)/u
    return sinc@coeff, deriv@coeff


def seed(cut):
    x,dw = grid(cut)
    e,_ = envelope(x)
    k = 2*pi*x
    a,b,c = [(dw*(k*e)**2)@(k**i) for i in range(3)]
    lam = sqrt(a/c)
    n0 = (sqrt(a*c)/b-1)/2
    check(b,1094.9091449,3.e-9)
    return x,dw,lam,b,n0


def mode(x, base, z):
    _,_,lam,b,n0 = base
    k = 2*pi*x
    a,da = envelope(x)
    h = k*a/(2*sqrt(lam*b))
    dh = k*(a+x*da)/(2*sqrt(lam*b))
    U,W = (1+lam*k)*h, (1-lam*k)*h
    du,dv = (1+lam*k)*dh+lam*k*h, (1-lam*k)*dh-lam*k*h
    n = z/(1-z)
    s = (n-n0)/(1+2*n0)
    def combine(u,v):
        return np.array([[sqrt(1+s)*u,sqrt(s)*v],
                         [sqrt(1+s)*v,sqrt(s)*u]])/np.sqrt([1+n,n])[:,None,None]
    return combine(U,W), combine(du,dv)


def inner(a,b,w):
    return np.einsum('ikp,jkp,p->ij',a.conj(),b,w)


def stats(base,z,width):
    x,dw,*_ = base
    f,df = mode(x,base,z)
    check(inner(f,f,dw),np.eye(2))
    n = z/(1-z)
    def moment(hf):
        M = inner(f,hf,dw)
        check(M,M.conj().T,1.e-7)
        diag = np.diag(M).real
        sq = np.trace(inner(hf,hf,dw)).real
        var = n*(sq-diag@diag)+2*n*(1+2*n)*abs(M[0,1])**2
        var += n*(1+n)*sum(diag)**2
        # Independent summation over the equal occupation numbers.
        total = second = 0.
        for j in range(256):
            prob = (1-z)*z**j
            total += prob*j*sum(diag)
            second += prob*(j*(sq-diag@diag)+2*j*j*abs(M[0,1])**2+(j*sum(diag))**2)
        check([total,second-total*total],[n*sum(diag),var],3.e-10)
        return n*sum(diag),var
    energy,A = moment(2*pi*x*f/width)
    center,G = moment(-1j*df)
    check(center,0.)
    _,joint = moment(2*pi*x*f/width-1j*df)
    check(joint,A+G)
    return np.array([energy,A,G])


def overlap(base,z,width,c,scale,shift):
    # Modulus squared of the vacuum-projection vector overlap. Check the
    # two-mode generating function against a Fock sum at each parameter.
    x,dw,*_ = base
    f,_ = mode(x,base,z)
    other,_ = mode(x*exp(scale),base,z)
    phase = np.exp(2j*pi*x*(shift+c*np.expm1(scale))/width)
    h = inner(f,other,dw*phase)
    a,b = h[0,0]*h[1,1],h[0,1]*h[1,0]
    disc = (1-z*(a+b))**2-4*z*z*a*b
    value = (1-z)**2/abs(disc)
    if value>1.+1.e-9:
        raise AssertionError('projection overlap')
    v0,v1 = 1.,a+b
    partial = 1+z*v1
    # Recursion for the return polynomial of |k,k>.
    for m in range(1,100):
        v0,v1 = v1, ((2*m+1)*(a+b)*v1-m*(a-b)**2*v0)/(m+1)
        partial += (z**(m+1))*v1
    check(value,abs(partial*(1-z))**2,2e-10)
    return value


def geometry():
    cross = seed(112)
    base = seed(224)
    factors = [(1-2*p,1.),(.5,1.),(1-r,.5)]
    rows = []
    for z,width in factors:
        m = stats(base,z,width)
        check(m,stats(cross,z,width),2.e-6)
        rows.append([z,width,*m])
    save('modes','z width energy translation_variance centered_dilation_variance',rows)
    E,T,F = np.array(rows[0][2:])+rows[1][2:]
    e,Q,G = rows[2][2:]
    print('Mode check. Occupation %.12g, conditional energy %.10f.'%(base[-1],E+e))
    out,lo = [],[]
    A = T+Q
    for c in np.linspace(.25,.75,51):
        B = .5*T+c*Q
        C = .25*T+c*c*Q+F+G
        det = A*C-B*B
        h = F+G+(c-.5)**2*T*Q/A
        check(det,A*h)
        if det < .25*(E+e)**2: raise AssertionError('uncertainty')
        out.append([c,E+e,.5*E+c*e,A,B,C,det,h,-1/h,sqrt(C),sqrt(C+(.5*E+c*e)**2)])
    for center in (.25,.5,.75):
        model = out[round((center-.25)*100)]
        def fidelity(scale,shift):
            return np.prod([overlap(base,z,w,.5 if j<2 else center,scale,shift)
                            for j,(z,w) in enumerate(factors)])
        for step in (.0005,.00025,.000125,.0000625,.00003125,.000015625,.0000078125,.00000390625):
            xx = (1-fidelity(0.,step))/step**2
            yy = (2-fidelity(step,0.)-fidelity(-step,0.))/(2*step**2)
            xy = (fidelity(step,-step)-fidelity(step,step)+fidelity(-step,step)-fidelity(-step,-step))/(8*step**2)
            lo.append([center,step,xx,xy,yy,xx/model[3]-1,xy/model[4]-1,yy/model[5]-1])
        check(lo[-1][2:5],model[3:6],.00002)
        print('Center %.2f. A %.6f B %.6f C %.6f reduced %.6f K %.10f'%
              (center,*model[3:6],model[7],model[8]))
    save('geometry','center energy mean_D A B C determinant reduced curvature speed vector_speed',out)
    save('overlap','center step A B C relative_A relative_B relative_C',lo)
    return out

def supports(a,b,cut=100):
    # Tracial mass, arithmetic mass and threshold crossing on the graph y -> qy.
    # Integrate over r=1/x. Within j<=r<j+1 there are at most two image shells.
    vol=mu=cross=0.
    for j in range(max(1,a//b),cut+1):
        k0=max(1,(j*b)//a)
        k1=((j+1)*b-1)//a
        for k in range(k0,k1+1):
            begin=max(b*j,a*k)
            end=min((j+1)*b,(k+1)*a)
            if begin>=end:
                continue
            n=lcm(lc[j],b*(lc[k]//gcd(a,lc[k])))
            vol+=((end-begin)*b/(begin*end))/n
            mu+=log(end/begin)/n
            if j>=2 and k==1:
                cross+=log(end/begin)/n
    return vol/V,mu/Z,cross/Z


def drive():
    partial = 0.
    rows = []
    for a in range(2,129):
        at_height = 0.
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            h,mu,k = supports(a,b)
            h2,c,_ = supports(a*a,b*b)
            if a<=8:
                check([h,mu,k],supports(a,b,68))
            if h>1/(a*V)+1.e-12 or h2>1/(a*a*V)+1.e-12:
                raise AssertionError('Haar upper bound')
            lam = h*h*h2
            at_height+=lam**2*h*c*(b/a-(b/a)**2)*k
            if a==2:
                if not (h>=t and c>=shell(4, 1)/(12*Z) and k>=p):
                    raise AssertionError('missing restricted contact')
                print('First q=2 mass %.10f  auxiliary %.10f  coefficient %.12g.'%
                      (h,c,at_height))
        partial+=at_height
        rows.append([a,at_height,partial,1/(7*V**7*a**7)])
    save('drive','height contribution running_gain remaining_upper',rows)
    print('Full drive, up to height 128: gain %.12g, height tail <= %.3g.' %
          tuple(rows[-1][2:]))
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    options=parser.parse_args()
    contact()
    finite()
    q=prime_sets()
    a=windows()
    b=coefficients()
    d=drive()
    g=geometry()
    if options.plot:
        from figures import draw
        draw(q,a,b,d,g)
    print('Checks passed. The affine metric is a comparison of detector states.')
