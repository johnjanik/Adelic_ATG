"""Finite verification for Note 46. Python 3.10+, no external packages."""
from fractions import Fraction as F
from itertools import product, combinations
from math import cos, pi, sin, isclose, acos, comb, lcm, log

from coherence import (certificate, coefficients, combine, cutoff, local, pair,
                       rational_mark, return_probability, score, twin_moment,
                       witness)


def moment_tests():
    # Periodic atomic examples. The table becomes singular after the support
    # size is reached. The final mass is read directly from the support.
    for d in range(1, 7):
        for b in (F(0), F(1, 4), F(1, 2), F(1)):
            m = [b+(1-b)*int(k % d == 0) for k in range(1, 10)]
            atom = b+(1-b)/d
            last = F(1)
            for j in range(1, 10):
                low, upper = local(m[:j])
                assert low <= atom <= upper <= last
                assert upper <= return_probability(m[:j])
                if j >= d:
                    assert low == upper == atom
                last = upper
    # If the phase is -1 with certainty the all-ones vector is outside
    # the range of the singular matrix.
    assert local([-1, 1, -1]) == (0, 0)
    for bad in ([2], [0, -2], [1, 0], [1, 1, 0], [-1, -1]):
        try:
            local(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    assert local([F(1, 2), 1]) == (F(3, 4), F(3, 4))
    assert local([F(1, 2), 0]) == (0, F(1, 2))


def returns():
    # Uniform vector return under each phase, compared with (6).
    for theta in (0, .012, .5, pi/2, 2.7, pi):
        last = 1
        for n in (1, 2, 4, 8, 16, 32, 64):
            z = complex(cos(theta), sin(theta))
            exact = abs(sum(z**k for k in range(n))/n)**2
            moments = [cos(theta*k) for k in range(1, n)]
            assert isclose(exact, float(return_probability(moments)), abs_tol=1e-12)
            assert exact <= last+1e-12
            last = exact
    for d in (1, 2, 4, 7, 12):
        order = cutoff(d)
        assert order & (order-1) == 0
        assert F(4, 7)*(1+F(d*(d+1), order))**2 < 1
        for k in range(1, order+2):
            # Count pairs contributing to the Fejer coefficient and restore
            # the first d moments as in the construction on page 11.
            coeff = F(max(order-k, 0), order) + (F(k, order) if k <= d else 0)
            assert twin_moment(d, k) == F(1, 8)+coeff**2/2
        for n in (1, d+1, d+2, 16, 64, order+2):
            ans = pair(d, n)
            r1 = return_probability([F(5, 8)]*(n-1))
            r2 = return_probability([twin_moment(d, k) for k in range(1, n)])
            assert ans["first detected loss"] == 1-r1
            assert ans["second detected loss"] == 1-r2
            assert (ans["detected difference"] == 0) == (n <= d+1)


def product_tests():
    a = F(25, 64)
    for d in range(1, 16):
        for err in (F(0), F(1, 100), F(1, 20)):
            u = local([F(5, 8)+err]*d)[1]
            for minimum in (a, F(19, 50), F(0)):
                result = certificate(d, minimum, err)
                assert result["measured transmission lower"] == minimum/u
                assert result["measured transmission upper"] == u
                assert result["each other transmission lower"] == minimum/u**2
                assert result["clears half at every prime"] == (2*minimum >= u)
    assert list(certificate().values())[:3] == [F(25, 48), F(3, 4), F(25, 36)]
    assert certificate(2, F(19, 50), F(1, 100))["measured transmission lower"] == F(114, 227)
    assert combine([(0, 0), (0, 1)], 0) == ([(0, 0), (0, 1)], 0)
    assert F(15, 16)*F(3, 8) == F(5, 8)*F(9, 16) == F(45, 128)
    try:
        combine([(0, F(1, 2))]*2, F(3, 8))
    except ValueError:
        pass
    else:
        raise AssertionError("impossible total accepted")


def mark_tests():
    for p in (2, 3, 5, 7):
        aux = set()
        for k in range(1, 4):
            result = rational_mark(p, k)
            x = p**k
            q = result["bounded mark"]
            assert 1 < q < 2 and q.denominator == x
            r = q.numerator
            assert all(any(i % j == 0 for j in range(2, i)) for i in range(x+1, r))
            assert all(r % j for j in range(2, r))
            assert r not in aux
            aux.add(r)
            D = lcm(*range(1, x+1))
            assert all(D % comb(x, i) == 0 for i in range(x+1))
            assert D**2/(144*q**6) >= F(2)**result["guaranteed gain in log2 signal, at least"]
    for n in (2, 4, 8, 16, 64):
        a = F(3, 4)
        raw, marks = [], []
        for k in range(1, n):
            mass = 1-F(1, 2**(k+1))
            a *= mass
            raw.append(F(1, 2)+F((-1)**k, 2))
            marks.append(raw[-1]*(2*mass-1))
        assert abs(return_probability(raw)-return_probability(marks)) <= 4*log(1/a)/n


def replica_tests():
    # Compare (22) with ordered pairs of phase translates giving F_256.
    m = coefficients()
    phi = acos(5/16)
    for k in range(257):
        count = len(set(range(256)).intersection(j+k for j in range(256)))
        reading = 29/64+(35/64)*(count/256)*cos(k*phi)
        assert abs(float(m[k])-reading) < 1e-12
        assert m[k] > 0 and m[k].denominator & (m[k].denominator-1) == 0
    assert min(m) == m[3] == F(208251, 16777216)
    g = score(m[1], m[3], m[4])
    assert g == F(141112755, 268435456)
    assert (g-F(1, 2))/F(171, 40) > F(6, 1000)
    for n in range(2, 101):
        assert witness(n)["this test rules out extension"] == (n >= 21)
    # Grid of angles. Check polynomial identity and the absence of triangles
    # by translating one vertex to zero.
    x = [cos(2*pi*j/360) for j in range(360)]
    edges = {j for j, y in enumerate(x) if 1e-10 < y < .7}
    for j, y in enumerate(x):
        poly = 9*y*(.7-y)*(1-y*y)
        assert poly <= int(j in edges)+1e-10
        assert abs(score(y, x[3*j % 360], x[4*j % 360])-poly) < 1e-10
    assert all((i-j) % 360 not in edges for i, j in combinations(edges, 2))
    for n in (2, 3, 4, 5):
        bound = witness(n)["replica ceiling"]
        for tail in product(range(5), repeat=n-1):
            v = (0,)+tail
            count = sum((72*(i-j)) % 360 in edges for i, j in product(v, repeat=2))
            assert F(count, n*(n-1)) <= bound


if __name__ == "__main__":
    for f in (moment_tests, returns, product_tests, mark_tests, replica_tests):
        f()
        print(f.__name__, "passed")
