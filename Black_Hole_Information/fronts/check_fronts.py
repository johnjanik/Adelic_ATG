"""Check the two arithmetic signals, clock choices and operational front tests.

All inequalities certifying the exact receiver use integer or rational arithmetic.
The finite graph and the plots are separate numerical diagnostics.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import exp, gcd, lcm, log, sqrt
import numpy as np


def save(name, columns, rows):
    with open(name+'.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


# Fixed-point enclosures for elementary integrals, exact rational sums thereafter.
D = 10**24
N = 64
B = 32
R = Q(3, 2)
lc = [1]
for j in range(1, 3*N+2):
    lc.append(lcm(j, lc[-1]))


def up(n, d):
    return (n+d-1)//d


@lru_cache(None)
def log_box(l, h):
    # log(h/l) = 2 atanh((h-l)/(h+l)). Each rounded term costs at most one unit.
    assert 0 < l <= h <= 2*l
    p, q = h-l, h+l
    s, a, b = 0, p, q
    for k in range(1, 56, 2):
        s += (2*D*a)//(k*b)
        a *= p*p
        b *= q*q
    # The tail from exponent 57 is <= 2*(1/3)^57 / (57*(1-1/9)).
    assert 18*D < 8*57*3**57
    return s, s+29


def cells(q, r, cap):
    """Joint domain P_q P_r. Endpoints in a common grid for w=1/x."""
    a, b = q.numerator, q.denominator
    c, d = r.numerator, r.denominator
    e = b*d
    for j in range(max(1, a//b, c//d), cap+1):
        for k in range(max(1, j*b//a), ((j+1)*b-1)//a+1):
            for m in range(max(1, j*d//c), ((j+1)*d-1)//c+1):
                l = max(j*e, k*a*d, m*c*b)
                h = min((j+1)*e, (k+1)*a*d, (m+1)*c*b)
                if l < h:
                    div = lcm(lc[j], b*(lc[k]//gcd(a, lc[k])), d*(lc[m]//gcd(c, lc[m])))
                    yield l, h, e, div, (j >= 2 and k == 1)


@lru_cache(None)
def raw(q, r=Q(1)):
    # Unnormalized tracial, arithmetic and crossing masses.
    lower = [0, 0, 0]
    upper = [0, 0, 0]
    for l, h, scale, div, hit in cells(q, r, N):
        n, d = D*(h-l)*scale, h*l*div
        lower[0] += n//d
        upper[0] += up(n, d)
        lo, hi = log_box(l, h)
        lower[1] += lo//div
        upper[1] += up(hi, div)
        if hit:
            lower[2] += lo//div
            upper[2] += up(hi, div)
    # Sum_{j>N} 1/(j L_j) <= 2^(1-N).
    extra = up(D, 2**(N-1))
    return [(Q(a, D), Q(b+extra, D)) for a,b in zip(lower, upper)]


V, Z, _ = raw(Q(1))


def mass(q, r=Q(1)):
    return tuple((l/v, h/u) for (l,h),(u,v) in zip(raw(q,r), (V,Z,Z)))


def midpoint(pair):
    return float(sum(pair)/2)


def shift(q, s, idx):
    # Change on P_q, P_(1/q) after applying {w_s, 1-P_s}.
    # Pull the second test back by q. On P_q the transformed P_r equals P_(qr).
    c = float(s)**idx

    def test(a):
        return (c*midpoint(mass(q, a/s)[idx])
                - midpoint(mass(q, a*s)[idx]))/float(a)**idx
    return test(Q(1)), test(q)


def components(q):
    (h0,h), (u0,u), (k0,k) = mass(q)
    (g0,g), (m0,m), _ = mass(q*q)
    lam = h*h*g
    norm = 2*lam
    energy = lam**2*u*h*m*(1/q+1/q**2)
    cross = lam**2*k*h*m*(1/q+1/q**2)
    l, t, c = midpoint((h0,h)), midpoint((m0,m)), midpoint((k0,k))
    f = (l*l*midpoint((g0,g)))**2*c
    a,b = shift(q, R, 0)
    d,e = shift(q*q, R*R, 1)
    x = f*t*(b/float(q)-a/float(q)**2)
    y = f*l*(d/float(q)-e)
    if q != R:
        assert abs(x) <= float(cross)*1.00001+1.e-30
        assert abs(y) <= float(R**2*cross)*1.00001+1.e-30
    return norm, energy, cross, x, y


def primary():
    H, _, K = mass(R)
    L, M, _ = mass(R**2)
    V0 = mass(R, 1/R)[0]
    Z0 = mass(R**2, 1/R**2)[1]
    v,z = V0[1],Z0[1]
    h,k,g,m = H[0], K[0], L[0], M[0]
    assert h > v and m > R**2*z
    assert h*h*g > 2*Q('0.0028')  # localization tolerance
    factor = (h*h*g)**2*k
    x = factor*(h-v)*m*(1/R+1/R**2)
    y = factor*h*((m-z)+(m-R**2*z)/R)
    rows = []
    for name,pair in zip(['V','Z','h','k','h_squared_label','mu_squared_label',
                          'trace_overlap','state_overlap'], [V, Z, H, K, L, M, V0, Z0]):
        a,b = pair
        rows.append([name, int(a*D), up(b.numerator*D,b.denominator), midpoint(pair)])
    save('domains','quantity lower_times_1e24 upper_times_1e24 midpoint',rows)
    return x,y


def certificate():
    x,y = primary()
    norm = energy = rest = Q(0)
    vx = vy = 0.
    rows = []
    detail = []
    count = 0
    for a in range(2, B+1):
        for b in range(1,a):
            if gcd(a,b) > 1:
                continue
            count += 1
            q = Q(a,b)
            n,e,c,i,j = components(q)
            if q != R:
                rest += c
            else:
                assert abs(i/float(x)-1) < 1.e-12 and abs(j/float(y)+1) < 1.e-12
            energy += e
            norm += n
            vx += i
            vy += j
            detail.append([str(q),a,float(n),float(e),float(c),i,j])
        gm = norm + 1/(V[0]**3*a*a)
        tail = 2/(7*V[0]**7*a**7)
        rows.append([a,count,float(norm),float(gm),float(energy),float(energy+tail),
                     float(rest),float(tail),float(rest+tail),vx,vy])
    save('sums','height ratios norm_part norm_upper moment_part moment_upper rest_part tail rest_upper signed2 signed3',rows)
    save('ratios','q height norm_upper moment_upper envelope signed2 signed3',detail)
    rem = rest + tail
    print('Exact enclosures using %d labels, %d shells.'%(count,N))
    print('Norm <= %.12g, moment <= %.12g, off-primary envelope <= %.12g.'%
          (gm, energy+tail, rem))
    print('Dominant contributions >= %.12g and %.12g in absolute value.'%(x,y))
    print('Signed diagnostics through height 32: %.12g %.12g.'%(vx,vy))
    Gmax, Emax = Q('0.027'), Q('5.2e-7')
    assert gm < Gmax and energy+tail < Emax and rem < Q('3.83e-9')
    assert x > Q('1.9926e-7') and y > Q('3.7756e-7')
    X,Y = Q('1.95e-7'), Q('3.68e-7')
    assert x-rem > X and y-R**2*rem > Y
    # A common bound on the higher powers for all height cutoffs >= 3.
    def error(t,s):
        r = 4*Gmax**2*t**2/30
        assert r < 1
        return (2+s)*Emax*Q(2,3)*Gmax**2*t**4/(1-r)
    results = []
    for j in range(1,121):
        a = Q(j,10)
        e,f = error(a,1),error(a,R**2)
        c,d = a*a*X-e, a*a*Y-f
        if a == 8:
            assert c > Q('9e-6') and d > Q('19e-6')
            print('At pulse 8, guaranteed contrasts > %.10g and > %.10g.'%(c,d))
        results.append([float(a),float(e),float(f),float(c),float(d)])
    save('contrasts','pulse error2 error3 lower2 lower_minus3',results)
    return results


def reservoirs():
    # The two tails for an unconditioned donor and log distance log(n).
    # Use a block bound beyond j=144 to keep even the smallest tail meaningful.
    rows = []
    for n in range(1,11):
        def tail(start, u):
            if u:
                value = sum(log(1+1/j)/lc[j] for j in range(start,145))/midpoint(Z)
            else:
                value = sum(1/(j*(j+1)*lc[j]) for j in range(start,145))/midpoint(V)
            # Use L_144 through j=512, then the exponential bound on L_j.
            assert (log(513/144)/lc[144]+2.**(-511))/float(V[0]) < 1.e-12*value
            return value
        p,f = tail(n*n,1), tail(n,0)
        assert p <= 2**(2-n*n)/float(Z[0]) and f <= 2**(2-n)/float(V[0])
        rows.append([n,log(n),p,f])
    assert abs(rows[0][2]-1)<1.e-12 and abs(rows[0][3]-1)<1.e-12
    save('donors','n log_distance forward_tail reverse_tail',rows)
    print('Donor masses at log 4: %.10g %.10g.'%tuple(rows[3][2:]))
    return rows


def finite_graph():
    # A synthetic finite ratio graph. This is not a replacement for the Haar integrals.
    import scipy.linalg as la
    labels = np.array([2,3,4,6,7,8])
    n = len(labels)
    states = [1./labels, np.ones(n), 1./labels**2]
    u,t,m = [z/z.sum() for z in states]
    f = (labels <= 4).astype(float)
    qlist = sorted({Q(int(a),int(b)) for a in labels for b in labels if a>b})

    def arrow(q):
        return (labels[:,None]*q.denominator == labels[None,:]*q.numerator).astype(float)

    def triple(a,b,c):
        return np.kron(np.kron(a,b),c)

    def prepare(p):
        v = arrow(R)
        return v@p+(np.eye(n)-v.T@v)@p

    G = np.zeros((n**3,n**3))
    J = []
    for q in qlist:
        w = arrow(q)
        joint = triple(w,w,w.T)
        lam = (w.sum()/n)**3
        G += lam*(joint+joint.T)
        J.append((float(q),lam,w))
    assert np.array_equal(arrow(Q(2)).sum(axis=0),f)
    A = triple(f,np.ones(n),np.ones(n))
    C = G@np.diag(A)@G
    D2 = C-(A[:,None]+A[None,:])*(G@G)*.5
    scale = np.log(labels)
    # r1-r2 and 2r1+r3 for x proportional to labels, squared labels on arm 3.
    i,j,k = np.meshgrid(scale,scale,scale,indexing='ij')
    for diag in [(i-j).ravel(), (2*i+2*k).ravel()]:
        assert np.max(abs((diag[:,None]-diag[None,:])*G)) < 1.e-14
    w, vec = la.eigh(G)
    rows = []
    for arm,p,d in [(0,t,m),(2,prepare(t),m),(3,t,prepare(m))]:
        pred = 0.
        for q,lam,W in J:
            low, high = W.sum(axis=0), W.sum(axis=1)
            k = u@(low*f-W.T@f)
            pred += lam**2*k*((p@high)*(d@low)/q-(p@low)*(d@high))
        rho = triple(u,p,d)
        exact = rho@D2.diagonal()
        np.testing.assert_allclose(pred,exact,rtol=1.e-11,atol=1.e-15)
        for eps in (.05,.1,.2,.4,.8,1.6,3.2):
            U = (vec*np.exp(-1j*eps*w))@vec.T
            P = abs(U)**2
            tmat = ((A[:,None]-A[None,:])*P)
            gain = np.sum(tmat@rho)
            np.testing.assert_allclose(gain, A@(P@rho-rho),atol=1.e-13,rtol=1.e-9)
            rows.append([arm,eps,pred,exact,gain,gain/eps**2])
    assert rows[7][2]>rows[0][2]>rows[14][2]
    assert all(rows[i+7][4]>rows[i][4]>rows[i+14][4] for i in range(7))
    save('finite','arm pulse formula diagonal_commutator gain scaled_gain',rows)
    print('Finite graph: %d ratios, %d states, %d pulses checked.'%(len(J),n**3,len(rows)))
    return rows


def clocks():
    flows = [('common',1,1,1),('split',1,.5,.75),('fast',1,3,2)]
    rows, path, tests = [],[],[]
    for name,c,v,w in flows:
        assert c+v == 2*w
        for j,rate in [(2,v),(3,w)]:
            # The offset below is only for testing affine cancellation.
            for offset in [0,.125,.5,.875,1]:
                t = lambda x:(x-offset)/rate
                assert abs((t(28)-t(12))*rate-16)<1.e-12
            for x in (2,4,8,12,16,24,28,32,64,128):
                rows.append([name,j,rate,x,(x-1)/rate,x/rate])
        for t in range(33):
            span=(max(c,v,w)-min(c,v,w))*t
            path.append([name,t,max(0.,span-1),span+1])
        for z in np.linspace(-1.25,1.25,21):
            # Composition of dilation about 0 with inverse dilation about b.
            for b in (c,v,w):
                for x in (-2.,0.,3.):
                    y=b+exp(-z)*(x-b)
                    assert abs(exp(z)*y-x-(exp(z)-1)*b)<1.e-13
            tests.append([name,z,np.expm1(z)*c,np.expm1(z)*v,np.expm1(z)*w])
    save('fronts','comparison arm rate separation earliest alignment',rows)
    save('width','comparison t lower upper',path)
    save('modular','comparison s target arm2 arm3',tests)
    print('Compared three modular cut pairs, measured in the same target units.')
    return rows,path


def pulse():
    from scipy.special import roots_legendre, jv, j0
    points, wt = roots_legendre(240)
    x = .5*(points+1)
    wt *= 3*x*(1-x)
    rows = []
    for j in range(401):
        a = j*.25
        exact = 6*(jv(2,2*sqrt(a))/a-2*jv(3,2*sqrt(a))/a**1.5) if a else 1.
        quad = wt@j0(2*np.sqrt(x*a))
        assert abs(exact-quad) < 1.e-12
        if a <= 12:
            term = total = 1.
            for k in range(1,60):
                term *= -a/(k*k)
                total += 6*term/((k+2)*(k+3))
            assert abs(total-exact)<1.e-12
        rows.append([a,exact,quad])
    save('current','phase response quadrature',rows)
    print('Coherent current diagnostic: 401 Bessel and quadrature comparisons.')
    return rows


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args = parser.parse_args()
    contrasts = certificate()
    tails = reservoirs()
    graph = finite_graph()
    fronts, widths = clocks()
    packets = pulse()
    if args.plot:
        from figures import draw
        draw(contrasts,tails,fronts,widths,packets)
    print('Passed. Speeds are consequences of specified clock comparisons.')
