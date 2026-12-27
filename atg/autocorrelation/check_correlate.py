"""Finite, independent checks for Adelic ATG 43. No third-party dependencies."""
from cmath import exp as cexp
from fractions import Fraction
from itertools import product
from math import comb, factorial, fsum, log, pi, sqrt

import correlate as c


def close(x, y, tol=1e-11):
    assert abs(x-y) <= tol, (x, y, tol)


def projections():
    # A finite Fourier average, with no wraparound on the tested support.
    for i, j in product(range(-3, 4), repeat=2):
        stationary = sum(cexp(2j*pi*k*(i+j)/16) for k in range(16))/16
        synchronized = sum(cexp(2j*pi*k*(i-j)/16) for k in range(16))/16
        close(stationary, int(i == -j))
        close(synchronized, int(i == j))
        close(stationary*synchronized, int(i == j == 0))
    for coeff in [1., 1j, 2+5j]:
        close((coeff*coeff.conjugate()).real, abs(coeff)**2)
    # Transfer a rectangular polynomial to the simultaneous character average.
    for radius in (0., .2, .5):
        for u, v in product(range(5), repeat=2):
            def signal(k):
                return 1+2*radius*cexp(2j*pi*k/13).real
            readout = sum(signal(u+k)*signal(v+k) for k in range(13))/13
            close(readout, 1+2*radius**2*cexp(2j*pi*(u-v)/13).real)
            assert c.pair(radius**2)["extendible"]
            close(c.pair(radius**2)["base"], 1+2*radius)
    assert c.pair(-.125)["positive"] and not c.pair(-.125)["autocorrelation"]
    assert not c.pair(.375)["extendible"] and c.pair(.375)["positive"]
    assert not c.pair(-.51)["positive"] and c.pair(0)["bounded"]


def decisions():
    # Enumerate the individual fair signs, independently of binomial tails.
    for n in range(2, 13):
        words = list(product([-1, 1], repeat=n))
        selected = [w for w in words if sum(w)**2 > n]
        tail = Fraction(len(selected), 2**n)
        pair = Fraction(sum(w[0]*w[1] for w in selected), 2**n)
        assert (tail, pair) == c.event(n)
        for s in (1, -1):
            g = [Fraction(1+s*(int(sum(w)**2 > n)-tail), 2) for w in words]
            assert min(g) >= 0 and max(g) <= 1
            assert sum(g) == 2**(n-1)
            assert sum(v*w[0] for v, w in zip(g, words)) == 0
            assert sum(v*w[0]*w[1] for v, w in zip(g, words)) == s*pair*2**(n-1)
            assert comb(n, 2)*(pair/2)**2 <= Fraction(1, 4)
    assert c.event(4)[1]/64 == Fraction(1, 512)
    close(float(c.event(4096)[1]*4096), c.LIMIT, .0001)


def chain_spectrum():
    for q, state in product((2, 3, 4, 5), (False, True)):
        chains, d = c.paths(q, state)
        atoms = c.spectrum(q, state)
        assert all(w >= 0 for x, w in atoms)
        close(fsum(w for x, w in atoms), 1.)
        close(fsum(x*w for x, w in atoms), 0.)
        close(fsum(x*x*w for x, w in atoms), .5)
        # Count closed walks on each path by an integer recurrence.
        for k in range(1, 9):
            exact = 0.
            for length, weight in chains:
                for i in range(length):
                    row = [int(i == j) for j in range(length)]
                    for _ in range(k):
                        row = [a+b for a, b in zip([0]+row[:-1], row[1:]+[0])]
                    exact += weight*row[i]
            close(fsum((2*d*x)**k*w for x, w in atoms), exact)
        for p in (0., .0001, .125, .25, .5, .9, 1.):
            # Directly minimize the threshold formula (27).
            check = min(t*p+fsum(max(0., x-t)*w for x, w in atoms) for t, _ in atoms)
            close(c.two_upper(p, q, state), check, 2e-10)
        close(c.paths(q, state, 150)[1], d)
    close(c.two_upper(.5, 3, True), .0216660012, 1e-10)
    close(c.two_upper(.5, 3, False), .0158327283, 1e-10)


def wick(k, a, b):
    # Ordered pairings of (A* A)^k. Index 1 denotes A*, index 0 denotes A.
    def pair(word):
        if not word:
            return 1.
        return (a if word[0] else b)*sum(pair(word[1:j]+word[j+1:])
                                         for j in range(1, len(word)) if word[j] != word[0])
    return pair([1, 0]*k)


def limits():
    for k in range(1, 7):
        close(wick(k, 1, 1), factorial(k))
    for q in (2, 3, 4, 5):
        r = 1/q
        m = r/(1-r)
        scale = sqrt(m*(1+m))
        weights = [(j, (1-r)*r**j) for j in range(360)]
        for k in range(1, 7):
            geometric = fsum(((1-r)*(j+1))**k*w for j, w in weights)
            close(wick(k, 1, r), geometric, 2e-10)
        for p in (0., .00001, 1/q**3, .05, .25, 1/q, .5, .75, .99, 1.):
            # Fill the discrete upper tail directly.
            mass, answer = p, 0.
            for j, w in reversed(weights):
                a = min(mass, w)
                answer += a*(j-m)/scale
                mass -= a
            close(c.state_limit(p, q), answer)
    close(c.state_limit(.5, 3), 1/(2*sqrt(3)))
    close(c.trace_limit(.5), log(2)/2)


if __name__ == "__main__":
    for check in (projections, decisions, chain_spectrum, limits):
        check()
        print(check.__name__, "passed")
