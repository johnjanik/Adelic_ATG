"""Independent position, frequency and primitive-arrow checks for the null bound."""
import csv
from fractions import Fraction as F
from math import exp, factorial, isclose, log, pi, sin, cos, sqrt, sinh
from pathlib import Path

import numpy as np
from scipy.integrate import quad


def close(x, y, tol=2.e-11):
    if not isclose(x, y, abs_tol=tol, rel_tol=tol):
        raise ArithmeticError((x, y))


def integrate(f, lower=0., upper=1.):
    return quad(f, lower, upper, epsabs=1.e-12, epsrel=1.e-12, limit=200)[0]


def unit_pulse(name, density, exact):
    energy = integrate(density)
    left = 2*pi*integrate(lambda v: v*density(v))
    right = 2*pi*integrate(lambda v: (1-v)*density(v))
    cost = 2*pi*integrate(lambda v: v*(1-v)*density(v))
    close(energy, 1)
    close(left, pi)
    close(right, pi)
    close(cost, exact)
    print(name, "P+, two half-line costs, interval nats, interval bits")
    print(" ".join(f"{w:.10f}" for w in [energy, left, right, cost, cost/log(2)]))


def pulses():
    # Original modular-response pulse and a profile with elementary Mellin data.
    coefs = [F(n, 5) for n in [-4, -4, 4, -1]]
    if -sum(v/(j*j) for j, v in enumerate(coefs, 1)) != F(133,144):
        raise ArithmeticError("Fourier factor")
    unit_pulse("Sine", lambda v: 128/5*sin(pi*v)**6*cos(pi*v)**2,
               pi/3+133/(144*pi))
    unit_pulse("Polynomial", lambda v: 210*v*v*(1-v)**2*(1-2*v)**2, pi/3)
    # Arbitrary affine scale and offset, including nonsymmetric pulses.
    for a, b in [(-4,2), (0,1), (.5,1.25)]:
        for m, n in [(2,2), (2,5), (6,3)]:
            def e(v):
                u = (v-a)/(b-a)
                return pi*(u**(m-1)*(1-u)**(n-1)*(m-(m+n)*u)/(b-a))**2
            P = integrate(e, a, b)
            L = 2*pi*integrate(lambda v: (v-a)*e(v), a, b)
            R = 2*pi*integrate(lambda v: (b-v)*e(v), a, b)
            D = 2*pi*integrate(lambda v: (v-a)*(b-v)*e(v)/(b-a), a, b)
            close(L+R, 2*pi*(b-a)*P)
            if not D <= min(L, R, pi*(b-a)*P/2):
                raise ArithmeticError("Cut comparison")
    print("Nine shifted and asymmetric checks passed")


def moment(m):
    # Integral (v(1-v))^(2m-2) (1-2v)^2 dv.
    return F(factorial(2*m-2)**2, factorial(4*m-3)*(4*m-1))


def frequency():
    for m in (2,3,4,8,16,32):
        weighted = F(factorial(2*m-1)**2, factorial(4*m-1)*(4*m+1))
        if weighted/moment(m) != F(2*m-1, 2*(4*m+1)):
            raise ArithmeticError("Moment")
    A = sqrt(105/(2*pi))

    def G(k):
        return A*(1+k*k)*(pi*k/sinh(pi*k) if k else 1.)/6

    for k in (0, .21, .5, 1, 2.3, 4):
        # v = exp(y)/(1+exp(y)); f(v) is even in y.
        numerical = 2*integrate(lambda y: A*exp(-2*y)/(1+exp(-y))**4*cos(k*y), 0, 32)
        close(G(k), numerical)
    mellin = integrate(lambda k: 2*pi*k*k*G(k)**2, 0., 24.)
    close(mellin, pi/3)
    print(f"Continuum Mellin integral through k=24 {mellin:.10f}")


def lattice():
    # q = a/b. The q factor cancels the exponential damping in G(k)^2.
    # This computes the quadratic coefficient, not the complete replica state.
    rows, count, total = [], 0, 0.
    for a in range(2, 4097):
        bs = np.arange(1, a)
        x = bs[np.gcd(a, bs) == 1]/a
        k = -np.log(x)/(2*pi)
        terms = (35*pi/6)*(k**2*(1+k*k)/(1-x))**2
        total += np.sum(terms)
        count += len(x)
        if a & (a-1) == 0:
            if a <= 64:
                from math import gcd
                qs = [i/j for i in range(2, a+1) for j in range(1,i) if gcd(i,j)==1]
                def direct(q):
                    k = log(q)/(2*pi)
                    return q*k*k*105/(2*pi)*((1+k*k)*pi*k/(6*sinh(pi*k)))**2
                close(total, sum(map(direct, qs)))
                if len(qs)!=count:
                    raise ArithmeticError("Multiplicity")
            rows.append((a, count, f"{total/count:.10f}", f"{total/count/(pi/3):.10f}"))
    with Path("arrows.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["height", "primitive_labels", "coefficient_nats", "fraction_of_limit"])
        w.writerows(rows)
    print("Last finite row", *rows[-1])


if __name__ == "__main__":
    print(f"Bits per R P+ {2*pi/log(2):.10f}, coherent ceiling {pi/log(2):.10f}")
    print(f"Schwarzschild bits per squared Planck energy {4*pi/log(2):.10f}")
    print(f"Fitted Planck units {sqrt(2**41*log(2)/(4*pi)):.6f}")
    pulses()
    frequency()
    lattice()
