"""Finite checks only. The analytic proof of convergence is in Note 38."""
from cmath import exp as phase
from fractions import Fraction
from math import cos, exp, fsum, gcd, isclose, lcm, log, log1p, pi, sin, sqrt, tau

from emergence import (K, amplitude, atoms, continuous, cuts, lattice, measure,
                       relative, source)


def near(x, y, tol=1e-11):
    assert abs(x-y) <= tol * max(1, abs(x), abs(y)), (x, y)


def arrow_check():
    # Integrate the range independently using the two endpoint divisibilities.
    # y' must be divisible by ell_r and a*ell_m / gcd(b, a*ell_m).
    cap = 80
    ell = [1]
    for j in range(1, cap+1):
        ell.append(lcm(j, ell[-1]))
    Z = fsum(log1p(1/j)/ell[j] for j in range(1, cap+1))
    near(Z, .9685743910, 1e-10)
    for a, b in lattice(14):
        q = Fraction(a, b)
        mu, reverse = source(q, cap)
        assert mu >= log(2)/(Z*b*ell[2*a]) - 1e-15 and reverse > 0
        pieces = []
        for r in range(1, int((cap+1)/q)+1):
            for m in range(max(r, int(q*r)), min(cap, int(q*(r+1)))+1):
                lo, hi = max(r, m/q), min(r+1, (m+1)/q)
                if hi > lo:
                    div = lcm(ell[r], a*ell[m]//gcd(b, a*ell[m]))
                    pieces.append(log(float(hi/lo))/div)
        assert isclose(reverse, fsum(pieces)/Z, rel_tol=5e-13)
        if b == 1:
            near(mu, fsum(log1p(1/j)/ell[j] for j in range(a, cap+1))/Z)
    near(source(Fraction(3, 2))[0], .406627985886, 1e-12)


def band_check():
    for L, n, total, rev, ratio in [
            (3, 3, .344836, .159155, .998394),
            (12, 35, .237909, .123787, .203277),
            (48, 535, .222174, .119758, .084175),
            (192, 8424, .220744, .119398, .011674)]:
        count, mass, back, shares = measure(L)
        assert count == n
        for x, y in [(mass, total), (back, rev), (relative(L, 24), ratio)]:
            near(x, y, 5.01e-7)
        near(mass, amplitude(L, 0))
        near(sum(shares), 1)
        for a, b, k, _ in atoms(L):
            near(exp(-tau*k), b/a)
            # S F = J delta^(1/2) F for a test on a signed pair.
            v = complex(k, 1-k)
            w = exp(-pi*k)*v.conjugate()
            near(exp(pi*k)*w.conjugate(), v)
    near(continuous(0), K)
    for z in (1, 2, 24):
        near(continuous(z), 0)
    near(measure(192)[1], K, 2e-4)
    near(measure(192)[2], 3/(8*pi), 5e-5)
    assert max(abs(x-1/3) for x in measure(192)[3]) < .002
    # Discrete quadrature for the complex continuum phase, away from its zeros.
    for z in (.33, 1.33, -2.39):
        near(amplitude(192, z), continuous(z), .0012)


def fluctuation_check():
    # Two ordered exponentials of a matrix unit and its adjoint. In source,
    # range order the normalized self-adjoint quadratures are X and Y.
    for q in (2, 5, 11):
        mu = q/(q+1)
        target = phase(-(1+1/q) - 1j*(1-1/q))
        errors = []
        for n in (10, 100, 1000, 10000):
            a = 1/sqrt(n*mu)
            first = cos(a)**2 - 1j*(2*mu-1)*sin(a)**2
            rev = cos(a)**2 + 1j*(2*mu-1)*sin(a)**2
            near(first**n, (rev**n).conjugate())
            errors.append(abs(first**n - target))
        assert all(v < u for u, v in zip(errors, errors[1:])), errors
        assert errors[-1] < .0001


def geometry_check():
    for a in (.1, 1, 2):
        for t in (-.2, 0., .13):
            moved, shift = cuts(a, t)
            near(moved+shift, a)
            assert (moved > a) == (t < 0)
            for p in (.25, 1., 3.5):
                near(phase(1j*shift*p),
                     phase(1j*a*p)*phase(-1j*a*(p*exp(-tau*t))))
                for y in (0., .78, 2., pi):
                    assert abs(phase(1j*a*p*phase(1j*y))) <= 1+1e-14
    # With g(x) = exp(-x*x/2), f = g', the skew form is
    # integral p^2*2*pi*exp(-p^2) dp on p>0 = pi integral (g')^2 dx.
    h = 1/2000
    near(h*fsum(tau*(j*h)**2*exp(-(j*h)**2) for j in range(20000)),
         pi*sqrt(pi)/2)
    # The odd cubic phase respects J but fails positive coefficient transport.
    k, s = 1., .5
    u = lambda v: phase(1j*v**3)
    near(u(k), u(-k).conjugate())
    assert (u(k)/u(k-s)).imag > 0


if __name__ == "__main__":
    arrow_check()
    band_check()
    fluctuation_check()
    geometry_check()
    print("Passed source/range, band, residue, ordered fluctuation, "
          "strip, translation, skew form and phase checks.")
