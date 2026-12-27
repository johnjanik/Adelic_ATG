"""Independent finite checks of Adelic ATG Note 41. Standard library only."""
from cmath import exp as cexp
from math import cos, exp, factorial, floor, fsum, log, pi, sqrt
from itertools import product
from fractions import Fraction as F
import random

import variation as v


def close(x, y, tol=3e-11):
    assert abs(x-y) < tol, (x, y)


def label_tests():
    rng = random.Random(41)
    powers = list(product(range(-3, 4), repeat=2))
    def q(e):
        return F(2)**e[0]*F(3)**e[1]
    def ell(e):
        x = q(e)
        return (max(x.numerator, x.denominator)-1).bit_length()
    def chi(e):
        return (-1)**e[1]
    # Compression of the first spin slot to one common resolution level.
    for level in (1, 2, 7):
        energy = {x: 1+ell(x)+sqrt(level)/4096 for x in powers}
        for x in powers:
            assert chi(x) == chi((-x[0], -x[1]))
            for y in powers:
                r = (x[0]-y[0], x[1]-y[1])
                assert q(x) == q(r)*q(y)
                assert chi(x)*chi(y) == chi(r)
                assert abs(energy[x]-energy[y]) <= ell(r)+1e-12
        coeff = {x: complex(rng.random(), rng.random()) for x in powers}
        base = energy[0, 0]
        for parity in (False, True):
            packet = {x: a*(chi(x) if parity else 1) for x, a in coeff.items()}
            close(sum(abs((energy[x]-base)*a)**2 for x, a in packet.items()),
                  sum(ell(x)**2*abs(a)**2 for x, a in coeff.items()))
            for tau in (.1, 1.2):
                close(sum(exp(-tau*energy[x]**2)*abs(a)**2 for x, a in packet.items()),
                      sum(exp(-tau*energy[x]**2)*abs(a)**2 for x, a in coeff.items()))
    # Weighted mixed measurement and parallelogram identity for arbitrary phases.
    for i in range(80):
        x = rng.random()*cexp(1j*rng.random()*2*pi)
        y = rng.random()*cexp(1j*rng.random()*2*pi)
        w = rng.random()
        close(abs(x-y)**2+abs(x+y)**2, 2*(abs(x)**2+abs(y)**2))
        close(w*(abs(x-y)**2-(abs(x)-abs(y))**2),
              2*w*(abs(x)*abs(y)-(x.conjugate()*y).real))


def independent_counts(s):
    # Direct factorial series at small means, with no mode normalization.
    def distribution(p):
        mean = s*v.rate(p)
        values = [exp(-mean)*mean**i/factorial(i) for i in range(65)]
        probs = {}
        for i, x in enumerate(values):
            for j, y in enumerate(values):
                probs[i-j] = probs.get(i-j, 0.) + x*y
        return probs
    x, y = distribution(2), distribution(3)
    for p, law in ((2, x), (3, y)):
        for i, mass in law.items():
            close(mass, v.difference(s, p).get(i, 0.))
    # Exact rational band membership and integer height, using separate enumeration.
    data = {}
    height = {}
    for i, j in product(x, y):
        f = F(2)**i * F(3)**j
        if 1 <= f < 2:
            data[j] = x[i]*y[j]
            height[j] = log(max(f.numerator, f.denominator))/sqrt(s)
    ref = v.band(s)
    close(sum(data.values())*sqrt(2*pi*s*v.SIGMA2), ref["scaled"])
    close(sum(data[j] for j in data if height[j] <= .3)/sum(data.values()), ref["retained"])
    close(sum(data[j]*exp(-(height[j]/log(2))**2) for j in data)/sum(data.values()), ref["heat"])
    # Test the full band, including entering labels, by a double loop.
    total = [0., 0., 0.]
    for i, j in product(range(-65, 65), repeat=2):
        if abs(i*log(2)+j*log(3)) > 1:
            continue
        for index in range(3):
            def amp(k, l):
                u = sqrt(x.get(k, 0)*y.get(l, 0))
                return u*(-1)**l if index and (index == 1 or abs(l) > .2*sqrt(s)) else u
            total[index] += sum(v.rate(p)*(amp(i+di, j+dj)-amp(i, j))**2
                                for p, di, dj in [(2, 1, 0), (3, 0, 1)])
    for r, actual in zip(total, v.variation(s).values()):
        close(r*sqrt(2*pi*s*v.SIGMA2), actual)


def gaussian_checks():
    close(v.A2, .28436350680033307)
    close(v.A3, .07505325046563512)
    for p in (2, 3):
        for s in (4, 256, 16384):
            law = v.difference(s, p)
            close(fsum(law.values()), 1)
            close(fsum(k*k*w for k, w in law.items()), 2*s*v.rate(p), 2e-8)
            for t in (0., .001, .01, .4, pi):
                close(fsum(w*cos(k*t) for k, w in law.items()),
                      exp(-2*s*v.rate(p)*(1-cos(t))))
    # Gaussian density integrated along the zero-log line by Simpson quadrature.
    density = lambda z: exp(-z*z/(4*v.A3)-(z*log(3)/log(2))**2/(4*v.A2))
    def integrate(f, end):
        n = 2000
        return end/(3*n)*fsum(f(k*end/n)*(1 if k in (0, n) else 2 if k%2 == 0 else 4)
                                for k in range(n+1))
    mass = integrate(density, 5.)
    for b, tau, a in ((0., 0., 0.), (.15, 1., .2), (.35, .2, .7), (.05, 4, .03)):
        g = v.limits(b, tau, a)
        close(integrate(density, 2*b/log(3))/mass, g["retained"])
        close(integrate(density, a)/mass, g["continuous"])
        close(integrate(lambda z: density(z)*exp(-tau*(z*log(3)/log(2))**2), 5)/mass,
              g["heat"])
    all_rates = v.limits(all_primes=True)
    close(all_rates["continuous"], .4840404909, 1e-9)
    close(all_rates["variation"], .3097955061, 1e-9)
    close(v.variation(16384)["threshold"], .2996779, 1e-7)
    close(v.band(16384)["heat"], .8284391, 1e-7)


if __name__ == "__main__":
    label_tests()
    for scale in (1, 4, 16):
        independent_counts(scale)
    gaussian_checks()
    print("Passed label, phase, interference, finite band, Poisson and Gaussian checks.")
