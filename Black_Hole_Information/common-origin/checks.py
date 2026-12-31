"""Independent numerical examples for the common-origin study. Run in this folder."""
import csv
from fractions import Fraction
from math import (cosh, exp, factorial, gcd, hypot, isclose, lcm, log,
                  pi, sin, sqrt)
from random import Random

import numpy as np
from scipy.integrate import quad
from scipy.special import iv, jv


def check(condition, context):
    if not condition:
        raise ArithmeticError(context)


def near(a, b, tol=2.e-11):
    check(isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b))


def save(filename, names, rows):
    with open(filename + '.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(names.split())
        w.writerows(rows)


def unit3(n):
    while n % 3 == 0:
        n //= 3
    return 1 if n % 3 == 1 else -1


def symbol(q):
    return unit3(q.numerator) * unit3(q.denominator)


def labels():
    # Local units of scaled records. The identities hold before any window cut.
    count = 0
    for a in range(2, 257):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            q = Fraction(a, b)
            for j in [1, 2]:
                for k in [3, 18]:
                    for m in [9, 54]:
                        check(symbol(j*q)*symbol(k*q) == symbol(j*k), q)
                        check(symbol(m/(q*q)) == symbol(Fraction(m)), q)
                        check(symbol(q*q) == 1, q)
            count += 1
    check(count == 19947, count)
    print(f"Both signs preserved for {count} rational steps and all eight unit triples.")

    # Exact rational example in the isolated 3/2 cell, with both unit signs.
    for y3 in (9, 18):
        a0 = (Fraction(3, 5), Fraction(3, 5), Fraction(4, 5))
        y0 = (2, 2, y3)
        feasible = set()
        for q in (Fraction(n, 2) for n in range(1, 4)):
            ratios = (q, q, 1/(q*q))
            ok = True
            for x, y, scale in zip(a0, y0, ratios):
                u, v = x*scale, y*scale
                ok &= u <= 1 and v % lcm(*range(1, int(1/u)+1)) == 0
            if ok:
                feasible.add(q)
        check(feasible == {1, Fraction(3, 2)}, feasible)

    L = [1]
    for j in range(1, 73):
        L.append(lcm(L[-1], j))
    V = sum(1/(j*(j+1)*L[j]) for j in range(1, len(L)))
    Z = sum(log(1+1/j)/L[j] for j in range(1, len(L)))
    base = (log(2)/3-log(1.5)/6)*log(4/3)/(36*V*Z**2*(pi**2/6))
    check(base > .001405, base)

    def h(a, b):
        # Integrate the source trace in w=1/x shells, including a second
        # partition where floor(b*w/a) changes.
        total = 0
        for j in range(1, len(L)):
            for k in range(max(1, b*j//a), b*(j+1)//a+1):
                lo = max(Fraction(j), Fraction(k*a, b))
                hi = min(Fraction(j+1), Fraction((k+1)*a, b))
                if lo < hi:
                    index = lcm(L[j], b*L[k]//gcd(a, L[k]))
                    total += (1/lo-1/hi)/index
        return float(total)/V

    lam = h(3, 2)**2*h(9, 4)
    check(.00561345989990 <= lam <= .00561345989991, lam)
    print(f"V={V:.10f}, Z={Z:.10f}, isolated source={base:.10f}, each sign={base/2:.10f}.")
    print(f"Exchange weight at 3/2 = {lam:.14f}.")
    return lam


def locking(lam):
    rng = Random(456)
    for _ in range(300):
        n = rng.randrange(2, 11)
        s = sorted(rng.sample(range(1, 50), n))
        # The connected graph test allows arbitrary symmetric positive weights.
        W = np.array([[0 if x == y else lam*min(x,y)/max(x,y)
                       for x in s] for y in s])
        d = np.array([rng.uniform(-3, 3) for _ in range(n)])
        D = np.diag(d)
        norm = np.linalg.norm(D@W-W@D, 'fro')**2/2
        lap = np.diag((W**2).sum(axis=0))-W**2
        near(norm, d@lap@d)
        gap = np.linalg.eigvalsh(lap)[1]
        check(norm+1e-13 >= gap*sum((d-d.mean())**2), 'alignment gap')
    W = np.kron(np.eye(2), [[0, lam], [lam, 0]])
    def defect(d):
        D = np.diag(d)
        return np.linalg.norm(D@W-W@D, ord=2)
    near(defect([0, 0, 8, 8]), 0)
    near(defect([0, 8, 0, 8]), 8*lam)
    print(f"300 connected alignment forms passed. Two pairs, offset eight, defects 0 and {8*lam:.10f}.")


def frames():
    rng = Random(871)
    for _ in range(500):
        n = rng.randrange(2, 10)
        a = np.array([exp(rng.uniform(-4, 4)) for _ in range(n)])
        ep, em = [[rng.uniform(0, 5) for _ in range(n)] for _ in range(2)]
        R = rng.uniform(.01, 3)
        ap, am = ep/a, em*a
        budget = R*(sum(ep)+sum(em))
        adapted = R*(a@ap+(1/a)@am)
        common = R*(max(a)*sum(ap)+max(1/a)*sum(am))
        near(adapted, budget)
        check(adapted <= common+1.e-11, 'nested profiles')
    rows = []
    for s in [1, 1.5, 2, 3, 4, 8, 16]:
        E = 4*cosh(log(s))
        common = E*s
        near(common/4, (s*s+1)/2)
        rows.append([s, f"{E:.8f}", f"{common:.8f}", f"{common/4:.8f}",
                     4, f"{2*pi*common/log(2):.6f}", f"{8*pi/log(2):.6f}"])
    save('frames', 'boost_factor original_energy shared_product excess_factor adapted_product shared_bits adapted_bits', rows)
    print("500 frame profiles passed. At boost factor four the common and adapted products are 34 and 4.")


def wave():
    # Real shear-free pulse supported on the null plane at 1 <= u <= 2.
    C = sqrt(105/(2*pi))
    def integral(f, a=1, b=2):
        return quad(f, a, b, epsabs=1.e-12, epsrel=1.e-12)[0]
    f = lambda u: C*(u-1)**2*(2-u)**2
    df = lambda u: 2*C*(u-1)*(2-u)*(3-2*u)
    V = pi*integral(lambda u: f(u)**2)
    plus = pi*integral(lambda u: df(u)**2)
    disk = 10*integral(lambda r: r*(1-r*r)**4, 0, 1)
    grad = 160*integral(lambda r: r**3*(1-r*r)**2, 0, 1)
    minus = (124/3+grad)*V/4
    near(plus, 1)
    near(minus, 1)
    near(disk, 1)
    near(grad, 20/3)
    check(1+hypot(1,1) < 3, 'diamond')
    print(f"Physical pulse E+={plus:.8f}, E-={minus:.8f}, sufficient radius 3.")

    # p^4 times F(t*p), with F(p)=i*p*integral exp(i*p*u) f(u) du.
    def numerator(p, t):
        a = np.exp(1j*p*t)
        return C*((-2*p*p/t**2+24/t**4)*(a*a-a)-12j*p/t**3*(a*a+a))
    for p in [.8, 1.3, 3.2, 5., 9.]:
        fp = 1j*p*(integral(lambda u: np.cos(p*u)*f(u))
                    +1j*integral(lambda u: sin(p*u)*f(u)))
        near(abs(numerator(p, 1)/p**4-fp), 0)
    for n in range(6):
        t = 3**n
        for p in [.3, 1.7, 4.4]:
            value = numerator(p+4*pi, t)-2*numerator(p+2*pi, t)+numerator(p, t)
            z = np.exp(1j*t*p)
            near(abs(value/(16*pi**2*C)+(z*z-z)/t**2), 0)
    print("Five Fourier integrals and 18 second-difference identities passed.")

    n = np.arange(-60, 61)
    b = jv(n, 1.)
    near(sum(b*b), 1)
    rows = []
    for d in (3., 9., 27., 81.):
        pos = sum(b*b*d**n)
        neg = sum(b*b*d**(-n))
        near(pos, neg)
        # Bessel identity from integrating |exp((z-z^-1)/2)|^2 at |z|=sqrt(d).
        near(pos, iv(0, sqrt(d)-1/sqrt(d)))
        for k in np.linspace(-3., 3., 101):
            near(abs(np.sum(b*np.exp(1j*n*k*log(d)))-np.exp(1j*sin(k*log(d)))),0)
        rows.append([int(d), 2, 3, f"{pos:.9f}", f"{neg:.9f}", f"{pos+neg:.9f}"])
    save('phase', 'd physical_energy physical_radius original_plus original_minus original_energy', rows)
    for k in range(2, 41):
        lower = .875/(2**k*factorial(k))
        check(lower <= jv(k,1) <= 1/(2**k*factorial(k)), 'harmonic bounds')
    print("404 scale phases and four arithmetic energy sums passed. Coefficient lower bounds through order 40.")


def receivers():
    # Parseval turns the symplectic pairing into a rational overlap derivative.
    # Work with the polynomial after translating its left endpoint to zero.
    from math import comb
    h = Fraction(1, 4)
    coeff = (0, 0, 1, -2, 1)
    total = Fraction(0)
    for i, u in enumerate(coeff):
        for j, v in enumerate(coeff):
            for k in range(j):
                total += (u*j*v*comb(j-1, k)*h**(j-1-k)
                          * (1-h)**(i+k+1)/(i+k+1))
    pair = total*Fraction(105, 2)
    check(pair == Fraction(-45603, 262144), pair)
    g = lambda t: t*t*(1-t)**2
    near(105/2*quad(lambda t: 2*g(t)*(t+.25)*(.75-t)*(.5-2*t), 0, .75)[0], float(pair))
    prefactor = exp(-.5/sqrt(12))
    phys = prefactor*abs(sin(2*float(pair)))
    alt = prefactor*abs(sin(2*jv(0, 1)*float(pair)))
    check(phys > .295 and alt > .227, 'contrast')
    print(f"Exact symplectic pairing {pair}. Contrast lower estimates {phys:.8f} and {alt:.8f}.")
    rows = []
    for d in (3, 9, 27, 81, 256, 1024, 4096, 16384):
        x = sqrt(d)-1/sqrt(d)
        E = float(iv(0, x))
        check(log(E) < sqrt(d), (d, E))
        rows.append([d, f'{E:.9g}', f'{6*E+1:.9g}', f'{log(E)/sqrt(d):.8f}'])
    save('readout', 'd energy_each_null corrected_upper log_energy_over_sqrt_d', rows)
    # Numerical check of the trace-cutoff estimates in the thin-slab proof.
    for L in [1, 2, 4, 8, 12]:
        r = exp(-L)
        integral = quad(lambda t: exp(-t)*(t/L)**2, 0, L)[0]
        near(2*r+2*integral, 4*(1-r*(1+L))/L**2)
        grad = quad(lambda t: pi/L**2, 0, L)[0]
        near(grad, pi/L)
    print("Five logarithmic cutoff integrals passed. The lower cost theorem is analytic.")


if __name__ == "__main__":
    locking(labels())
    frames()
    wave()
    receivers()
