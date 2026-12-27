"""Independent finite checks for Preparing arithmetic observables, Note 42."""
from cmath import exp as cexp
from math import cos, exp, fsum, isclose, log, pi, sqrt
from fractions import Fraction
from itertools import product

import prepare as p


def close(a, b, tol=2e-12):
    assert abs(a-b) < tol, (a, b)


def character(q, u, v):
    return cexp(2j*pi*(q[0]*u+q[1]*v)/16)


def twirl():
    # A two-prime finite average with arbitrary complex coefficients.
    labels = [(0, 0), (1, 0), (-2, 1), (2, 2), (0, -1)]
    coefs = [1., -.6, 1+2j, .5j, -.2-.3j]
    for q, c in zip(labels, coefs):
        for r, d in zip(labels, coefs):
            value = sum(c*d.conjugate()*character(q, u, v)*character(r, u, v).conjugate()
                        for u, v in product(range(16), repeat=2))/256
            close(value, (abs(c)**2 if q == r else 0))
    # A one-arm parity changes only the odd powers of three.
    assert [(-1)**j for i, j in labels] == [1, 1, -1, 1, -1]


def detectors():
    for i in range(401):
        z = cexp(1j*pi*i/200)
        l = 5/8+(z+1/z)/4-(z*z+1/(z*z))/16
        close(l, 1-(1-z.real)**2/4)
        assert -1e-12 <= l.real <= 1+1e-12
        close(abs(1+z-z*z)**2, 1+4*z.imag**2)
    for phase in (0, 60, 90, 120, 180):
        result = p.pointer(45, phase)
        close(result["success"], (1+p.A3)/4)
        close(result["signal"], p.A3*cos(phase*pi/180)/(1+p.A3))
        close(result["idle"], cos(phase*pi/360)**2)
    for t in range(0, 91, 5):
        a, b = p.pointer(t, 0), p.pointer(90-t, 180)
        close(a["success"]+b["success"], (1+p.A3)/2)
        close(a["idle"]+b["idle"], 1.)
        close(a["signal"]*a["success"]+b["signal"]*b["success"], 0)
    coeff = [.3, .4, sqrt(.75)]
    mu = [1, p.A3, p.rate(9)]
    sa = sum(c/sqrt(m) for c, m in zip(coeff, mu))
    r = [c/sqrt(m)/sa for c, m in zip(coeff, mu)]
    close(sum(r), 1.)
    close(sum(x*x*m for x, m in zip(r, mu)), 1/sa**2)


def heat():
    for s, prime in product([1, 4, 64, 1024], (2, 3)):
        raw = p.difference(s, prime)
        mid = p.bridge(s, prime)
        double = p.difference(2*s, prime)
        close(fsum(raw.values()), 1.)
        close(fsum(mid.values()), 1.)
        close(fsum(w*w for w in raw.values()), double[0])
        close(fsum(k*k*w for k, w in raw.items())/(2*s*p.rate(prime)), 1.)
        assert fsum(k*k*w for k, w in mid.items()) <= s*p.rate(prime)
        for j in (1, 2, 5):
            z = fsum(sqrt(w*mid.get(k+j, 0.)) for k, w in mid.items())
            close(z, double[j]/double[0])
    # Independently integrate the Bessel formula in (6).
    def i0(x):
        return fsum(exp(x*cos(2*pi*k/256)) for k in range(256))/256
    for t in (0., .5, 1.5, pi):
        x = 16*p.A3
        close(fsum(w*cos(j*t) for j, w in p.bridge(4, 3).items()), i0(x*cos(t/2))/i0(x))
    assert p.paired(16384)["same"] < .00004
    close(p.paired(16384)["relative"], 8*p.A3, .00031)
    for s in p.SCALES:
        close(p.paired(s, 0)["relative"], p.paired(s, 180)["same"])


def sources():
    close(p.source_log(0), 0.)
    close(p.rate(3), .07505325046563512)
    # Integrate the source using the merged list of all section endpoints.
    # For a single denominator prime the permitted subgroup is M(n) divided
    # by a divisor of gcd(d, M(n)/M(k)). This checks the lcm calculation.
    from math import gcd
    for j in range(-15, 16):
        q = Fraction(3)**j*Fraction(2)**p.band_index(j)
        assert 1 <= q < 2
        d = q.denominator
        cuts = sorted({Fraction(i) for i in range(1, 129) if i >= q} |
                      {i*q for i in range(1, 129) if i*q < 128})
        result = 0.
        for a, b in zip(cuts, cuts[1:]):
            x = (a+b)/2
            n, k = int(x), int(x/q)
            result += log(float(b/a))*gcd(d, p.LEVELS[n]//p.LEVELS[k])/p.LEVELS[n]
        close(exp(p.source_log(j))*d, result/p.Z)
    for shift, expected in {1: .4639284357, 5: .1815221185,
                            12: .0084477480, 41: 3.2289632949e-9}.items():
        assert isclose(p.overlap_limit(.5, shift), expected, rel_tol=1e-8)
        close(p.overlap_limit(.5, shift),
              p.correlate([(j, 1.) for j in range(-100, 101)], .5, shift))
        for s in (4, 64, 1024):
            data = p.overlap(s, 0, shift)
            close(data["ideal"], data["actual"])
            assert 0 <= data["actual"] <= 1
    close(p.overlap_limit(0, 5), .924812503606)
    close(p.overlap(16384)["actual"], .180342285, 1e-9)


if __name__ == "__main__":
    for check in (twirl, detectors, heat, sources):
        check()
        print(check.__name__, "passed")
