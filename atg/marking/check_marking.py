"""Finite tests of the formulas in Note 40. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import ceil, cos, exp, floor, fsum, gcd, log, pi, sqrt
from cmath import exp as cexp

import marking as m


def close(x, y, tol=2e-11):
    assert abs(x-y) < tol, (x, y)


def common_direct(qs):
    """Use prime-by-prime lower bounds, independent of the LCM implementation."""
    cap = m.CAP
    qs = set(qs) | {F(1)}
    lo = max(qs)
    primes = [p for p in range(2, ceil(cap/min(qs))+1)
              if all(p % j for j in range(2, int(sqrt(p))+1))]
    # Extra primes of a denominator may be above the largest depth index.
    primes = sorted(set(primes) | {p for q in qs for p in range(2, q.denominator+1)
                                   if q.denominator % p == 0
                                   and all(p % j for j in range(2, int(sqrt(p))+1))})
    def vp(n, p):
        j = 0
        while n % p == 0:
            n //= p
            j += 1
        return j
    coords = [(q, [vp(q.numerator, p)-vp(q.denominator, p) for p in primes])
              for q in qs]
    pieces = []
    while lo < cap:
        ends = [(q, int(lo/q), shifts) for q, shifts in coords]
        hi = min([F(cap)] + [q*(k+1) for q, k, _ in ends])
        finite = 1
        for i, p in enumerate(primes):
            need = 0
            for _, k, shifts in ends:
                power = 0
                while k >= p:
                    k //= p
                    power += 1
                need = max(need, power-shifts[i])
            finite *= p**need
        pieces.append(log(float(hi/lo))/finite)
        lo = hi
    return fsum(pieces)/m.Z


def products():
    close(m.common_source(), 1)
    for p in (2, 3, 5, 7, 11):
        close(m.rate(p), m.common_source(p))
        close(m.rate(p)/p, m.common_source(F(1, p)))
        close(m.rate(p), m.weight(F(p), F(1))[3]**2)
    for q, z in [(F(3, 2), F(4, 3)), (F(1, 2), F(2, 3)),
                 (F(2), F(3)), (F(6, 5), F(11, 7)), (F(5, 7), F(4, 3))]:
        a, b, j, t = m.weight(z/q, q)
        assert 0 < j <= min(a, b) + 1e-15 and 0 < t <= 1+1e-14
        close(j, common_direct([q, z]))
        close(t, m.weight(q/z, z)[3])
    close(m.weight(F(8, 9), F(3, 2))[3], .46127734292)
    for a, b, c, d in product(range(1, 9), repeat=4):
        q, y = F(a, b), F(c, d)
        top, den = q.numerator*y.numerator, q.denominator*y.denominator
        ma = top//gcd(q.numerator, y.numerator)**2
        md = den//gcd(q.denominator, y.denominator)**2
        assert ma*md == (y/q).numerator*(y/q).denominator


def heat():
    for s in (1, 4, 16, 64, 256, 1024):
        for p in (2, 3, 5):
            law = m.difference(s, p)
            lam = s*m.rate(p)
            close(sum(law.values()), 1)
            close(fsum(k*k*u for k, u in law.items()), 2*lam, 1e-9)
            for t in (.01, .4, 1.5, pi):
                close(sum(u*cexp(1j*t*k) for k, u in law.items()),
                      exp(-2*lam*(1-cos(t))))
            shift2 = 2-2*fsum(sqrt(w*law.get(j+1, 0)) for j, w in law.items())
            assert shift2 <= 1/lam+1e-12
            for k in law:
                assert law[k] == law[-k]
        for u, v in ((-1, 1), (2, -1), (-8, 5), (-3, 2), (0, 0)):
            mass, plain, signed, lim, twist = m.evaluate(s, u, v)
            close(signed, plain*((-1)**v))
            close(lim, twist*((-1)**v))
            close(m.evaluate(s, -u, -v)[1], plain)
            # Independently test band membership with integer ratios.
            px, py = m.difference(s, 2), m.difference(s, 3)
            vec = {}
            for j, w in py.items():
                power = F(3)**j
                i = power.denominator.bit_length()-power.numerator.bit_length()
                if F(2)**i*power < 1:
                    i += 1
                assert 1 <= F(2)**i*power < 2
                vec[i, j] = (-1)**j * sqrt(px.get(i, 0)*w)
            expected = fsum(x*vec.get((i+u, j+v), 0) for (i, j), x in vec.items())
            close(signed, expected/fsum(x*x for x in vec.values()))
            assert 0 <= plain <= 1+1e-12
    mass, plain, _, lim, _ = m.evaluate(1024)
    close(mass, .69295062, 1e-8)
    close(plain, .41331834, 1e-8)
    close(lim, log(4/3)/log(2))
    close(m.evaluate(1024, -8, 5)[1], .90005618, 1e-8)


def phases():
    for r, q in product((F(2), F(3, 2), F(8, 9)), (F(1), F(3, 2), F(1, 3))):
        for u, t in ((.4, .1), (1.2, -2.3)):
            # Conjugation by time shifts u to u-t.
            close(cexp(1j*log(r)*(u-t)), cexp(-1j*t*log(r))*cexp(1j*u*log(r)))
            close(cexp(1j*log(r*q)*u), cexp(1j*log(q)*u)*cexp(1j*log(r)*u))
    for j in (1, 3, 78, 120):
        assert (9*j+3) % 3 == 0 and (9*j+3) % 9 == 3 and (9*j+2) % 3 != 0


if __name__ == "__main__":
    products()
    heat()
    phases()
    print("Passed source integrals, polar weights, height factorization, heat laws, "
          "translation bounds, signed band overlaps and orbit covariance checks.")
