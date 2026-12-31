"""Checks for the second cut. Run in this directory with Python 3, NumPy and SciPy."""
import csv
from fractions import Fraction as Q
from math import comb, exp, log, log2, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def close(a, b, eps=2.e-10):
    check(abs(a-b) < eps*(1+abs(b)), (a, b))


def save(name, columns, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def mul(f, g):
    out = [Q(0)]*(len(f)+len(g)-1)
    for j, x in enumerate(f):
        for k, y in enumerate(g):
            out[j+k] += x*y
    return out


def integ(f, a=Q(0), b=Q(1)):
    return sum(x*(b**(j+1)-a**(j+1))/(j+1) for j, x in enumerate(f))


def pulse(a, r):
    # f(u) = C * [(u/r-a)(a+1-u/r)]^2 on (ar,(a+1)r)
    prod = mul([-a, 1/r], [a+1, -1/r])
    return mul(prod, prod)


def der(f):
    return [j*x for j, x in enumerate(f) if j]


def sigma(r, a=Q(1), b=Q(1)):
    # Im <xi_(a,r), xi_(b,1)> with pi*C^2=105/2.
    lo, hi = max(r*a, b), min(r*(a+1), b+1)
    if hi <= lo:
        return Q(0)
    return Q(105, 2)*integ(mul(pulse(a, r), der(pulse(b, Q(1)))), lo, hi)


def norm():
    # Twice the current norm is the full fractional Sobolev double integral.
    # Use f(v)=v^2(1-v)^2, dropping C temporarily. Split off both exterior tails.
    f = pulse(Q(0), Q(1))
    terms = {(i, n-1-i): f[n] for n in range(1, len(f)) for i in range(n)}
    square = sum(c*d/Q(i+k+1)/Q(j+l+1) for (i,j), c in terms.items()
                 for (k,l), d in terms.items())
    exterior = 4*integ(mul(f, f)[1:])
    m_pi = Q(105,4)*(square+exterior)
    check(m_pi > 0, 'positive norm')
    # Independent check by integration by parts of the logarithmic kernel.
    def integrand(v):
        coeff = der(f)
        # t = v-u in the inner integral over u in (0,v).
        powers = [sum(c*comb(n,j)*v**(n-j)*(-1)**j
                      for n,c in enumerate(coeff) if n>=j) for j in range(4)]
        inside = sum(float(x)*v**(j+1)*(log(v)-1/(j+1))/(j+1)
                     for j,x in enumerate(powers))
        return -2*(2*v-6*v*v+4*v**3)*inside
    close(quad(integrand,0,1,epsabs=1.e-13)[0]*52.5, float(m_pi))
    print(f"pi times the squared wave norm = {m_pi}.")
    return float(m_pi)/pi


def scan(m):
    left, right = Q(3,8), Q(7,4)
    a = Q(3,4)
    z = exp(-m/2)
    check(sigma(Q(1), b=a) == -Q(45603,262144), 'alignment')
    check((1+right)/(1+left) == 2 and 2-right == Q(1,4), 'edge inversion')
    def contrast(r):
        return z*sin(2*float(sigma(Q(r), b=a)))
    print(f"Alignment contrast {abs(contrast(1)):.10f}. Scale support hull [3/8,7/4].")
    save('scan', 'scale signed_contrast',
         [(f"{i/400:.5f}", f"{contrast(Q(i,400)):.13g}") for i in range(120, 761)])
    rows = []
    for k in (2, 3, 4, 6, 8, 10, 12):
        level = 10.**(-k)
        test = lambda r: abs(contrast(r))-level
        l = brentq(test, float(left), .55, xtol=1.e-14)
        r = brentq(test, 1.22, float(right), xtol=1.e-14)
        ratio = (1+r)/(1+l)
        offset = ratio-r
        rows.append([f'{level:.0e}']+[f'{v:.10f}' for v in
                     [l,r,ratio,offset,(l-float(left))/level**.25,
                      (float(right)-r)/level**.25]])
    save('thresholds', 'threshold left right width_ratio offset left_scaled right_scaled', rows)
    for edge, sign, factor in [(left,1,2), (right,-1,1)]:
        h = Q(1,10**6)
        near = float(abs(sigma(edge+sign*h, b=a))/(factor*h)**4)
        close(near, 35/(4*float(edge)**2), 3.e-5)
    print("Verified both fourth-order edges and seven threshold pairs.")


def chain(m):
    # A past step is the inverse of the forward ratio. Absolute phases agree.
    ratio = Q(17,16)
    angle = [sigma(ratio**i) for i in range(14)]
    check(angle[11] != 0 and angle[12] == angle[13] == 0, 'separation')
    # For s>=0 the imaginary product <f,V_s f> is -sigma(exp(s)).
    S = [-v for v in angle]
    values = [S[1]]+[S[n-1]-S[n]+S[1] for n in range(2,14)]
    check(all(Q(0)<v<Q(1,2) for v in values), 'invertibility')
    rows = [(j, str(x), f"{float(x):.11f}", f"{sin(2*float(x)):.11f}")
            for j,x in enumerate(values,1)]
    save('chain', 'step angle_fraction angle abs_sine', rows)
    print(f"Step 17/16. Smallest |sin(2 theta)| {min(sin(2*float(x)) for x in values):.10f}.")
    print(f"Cosine vacuum error bound at 256 disjoint copies {sqrt((exp(m)-1)/256):.8f}.")


def flags():
    # Earlier rigorous enclosures, arm two and arm three respectively.
    with open(Path(__file__).parent/'../fronts/domains.csv',encoding='utf-8') as f:
        domain = {r['quantity']:r for r in csv.DictReader(f)}
    for name in ['h','mu_squared_label']:
        h = float(domain[name]['midpoint'])
        check(0<h<.5, 'range')
        print(f"{name}: p={h:.10f}, flag entropy <= {-h*log2(h)-(1-h)*log2(1-h)+1.e-9:.9f} bits.")


def filter_test():
    # A real all-pass filter in log position. Its action on each polynomial
    # can be integrated without truncating the power-law tail at the origin.
    C = sqrt(105/(2*pi))
    def integral(fun, a, b):
        return quad(fun, a, b, epsabs=5.e-12, epsrel=2.e-12, limit=200)[0]
    def mode(a, u):
        return C*((u-a)*(a+1-u))**2 if a <= u <= a+1 else 0.
    def prime(a, u):
        return 2*C*(u-a)*(a+1-u)*(2*a+1-2*u) if a <= u <= a+1 else 0.

    rows = []
    for lam in [4., 2., 1., .75, .6, .55, .51, .501, .5001]:
        def correction(a, u):
            if u >= a+1:
                return 0.
            start = max(a, u)
            return 2*lam*u**lam*integral(lambda v: mode(a,v)*v**(-lam-1), start, a+1)

        def value(a, u):
            return correction(a,u)-mode(a,u)

        def derivative(a,u):
            return (lam*correction(a,u)-2*lam*mode(a,u))/u-prime(a,u)

        def both(a, k):
            c = correction(a,a)
            lower = lam**2*c**2*a**(k-1)/(2*lam+k-1)
            return pi*(lower+integral(lambda u: u**k*derivative(a,u)**2,a,a+1))

        e, d = both(1,0), both(1,1)
        close(d,1.5)
        close(both(.75,1),1.25)
        check(e>1, 'energy order')
        zero = correction(1,1)/(2*lam)+integral(lambda u: u**(lam-1)*value(1,u),1,2)
        close(zero, 0.)
        for r in (.42, .65, 1., 1.2, 1.84):
            pts = sorted(set([min(.75,r), r, 2*r, .75, 1.75]))
            # Both smears are power laws up to the first breakpoint.
            start = pts[0]
            symp = value(1,start/r)*value(.75,start)/2
            symp += sum(integral(lambda u: value(1,u/r)*derivative(.75,u),a,b)
                        for a,b in zip(pts,pts[1:]))
            close(pi*symp,float(sigma(Q(r),b=Q(3,4))))
        rows.append([lam, f"{e:.10f}",f"{d:.8f}",f"{2*e:.9f}",2,f"{(2*lam-1)*e:.9f}"])
    save("filter", "lambda marked_energy boost_moment marked_product history_product scaled_energy", rows)
    print("Nine localized filters. 45 independent scan comparisons, 18 boost moments, nine zero moments passed.")


def laplace():
    # h(t)=f(2 exp(-t)) is the reversed logarithmic pulse, c=log(2)/2.
    # Check the hyperbolic representation and resolve zeros on the imaginary axis
    # of the centered transform. The exclusion off that axis is analytic.
    c = log(2)/2
    def I(y):
        return 2*quad(lambda x:(np.cosh(c)-np.cosh(x))**2,0,c,weight='cos',
                      wvar=y,epsabs=1.e-15)[0]
    roots=[]
    for a,b in zip(range(120),range(1,121)):
        if I(a)*I(b)<0:
            roots.append(brentq(I,a,b))
    check(len(roots)>6,'centered transform')
    for k in (0., 1., 10., 50., 150., 300.):
        z = 1j*k
        direct = sum(w*quad(lambda t: part(np.exp(-z*t)*(2*exp(-t)-1)**2*(2-2*exp(-t))**2),
                            0,2*c,epsabs=1.e-13, limit=150)[0]
                     for w,part in [(1.,np.real),(1j,np.imag)])
        via_center = 32*sum(w*quad(lambda x: part(np.exp(-(z+2)*(x+c))*(np.cosh(c)-np.cosh(x))**2),
                            -c,c,epsabs=1.e-13,limit=150)[0]
                         for w,part in [(1.,np.real),(1j,np.imag)])
        close(direct,via_center,1.e-12)
    print('First centered imaginary zero heights: '+', '.join(f'{x:.7f}' for x in roots[:4]))


def order_test():
    # Check the logarithm integral for matrix modular eigenvalues.
    for p in (.12, .3, .79):
        rho = np.array([p,1-p])
        delta = np.diag((rho[:,None]/rho[None,:]).ravel())
        near_unit = np.diag(delta)
        for j in range(4):
            w = near_unit[j]
            d = quad(lambda t: (w-1)/((1+t)*(w+t)),0,np.inf)[0]
            close(d,log(w))
    print("12 scalar resolvent identities passed. No finite-dimensional inclusion is inferred.")


def echo_test(m):
    # Add a distant, weak scaled detector to the signal. In this normalization
    # the original and added real derivatives have disjoint compact support.
    rows = []
    for d in (4, 16, 256, 4096):
        eps = Q(1,d)
        def energy_at(a,r):
            g = der(pulse(a,Q(r)))
            return Q(105,2)*integ(mul(g,g),r*a,r*(a+1))
        a=Q(3,4)
        single=energy_at(a,1)
        added=energy_at(Q(1),d)
        check(single==1 and added==Q(1,d),'wave energies')
        energy=single+eps**2*added
        charge=2*d*energy
        check(charge==2*d+2*eps**2, 'product')
        for i in range(1,201):
            r=Q(i,100)
            check(sigma(r/d)==0,'no detector change within original scan')
        # On the added band the shifted original signal has vanished.
        late=[exp(-m/2)*sin(2*float(eps*sigma(Q(i,100)))) for i in range(50,201)]
        bound=2*m*exp(-m/2)*float(eps)
        check(0<max(map(abs,late))<=bound, 'late detector response')
        rows.append([d,str(eps),2*d,f'{float(energy):.13f}',f'{float(charge):.10f}',
                     f'{max(map(abs,late)):.11f}',f'{bound:.11f}'])
    save('echo','d amplitude cut marked_energy history_product late_sample late_bound',rows)
    print('Four distant echoes. 800 unchanged comparisons and 604 late samples passed.')


def rigidity_test():
    # Infer the common multiplier on polynomial moments using a displaced copy.
    def moments(a,n):
        return integ([Q(0)]*n+pulse(a,Q(1)),a,a+1)
    for scale in (Q(1,4),Q(1),Q(7,3)):
        r=[-scale]
        for n in range(1,16):
            g,m=moments(Q(3,4),n),moments(Q(1),n)
            check(g<m,'moment order')
            r.append(sum(comb(n,j)*(-scale/4)**(n-j)*r[j]*moments(Q(1),j)
                         for j in range(n))/(g-m))
            check(r[-1]==-scale**(n+1),'moment rigidity')
    print('45 displaced moment ratios checked in exact arithmetic.')


if __name__ == "__main__":
    m = norm()
    scan(m)
    chain(m)
    flags()
    filter_test()
    laplace()
    order_test()
    echo_test(m)
    rigidity_test()
