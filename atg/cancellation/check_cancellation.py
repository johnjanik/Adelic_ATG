"""Independent finite checks for Note 49. These checks do not prove the limit results."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod

from cancellation import (blocks, block_kernel, laws, lower, neutral, region,
                          resolution, response, sign_table)


def average(values):
    values = list(values)
    return Q(sum(values), len(values))


def split(y):
    # The rational test points have nonzero 2-adic components.
    y = Q(y)
    v = 0
    while y.numerator % 2 == 0:
        v += 1
        y /= 2
    while y.denominator % 2 == 0:
        v -= 1
        y *= 2
    return v, y


def test_units():
    units = range(1, 16, 2)
    assert all(sum(a*b % 16 == h for a, b in product(units, repeat=2)) == 8
               for h in units)
    for a, b, j, k in product(units, units, range(3), range(3)):
        x, y = a << j, b << k
        for q in (Q(2), Q(3, 2), Q(16, 9), Q(7, 15), Q(9, 8)):
            v, ax = split(x*q)
            w, by = split(y/q)
            e, _ = split(q)
            assert ax*by == a*b and (v, w) == (j+e, k-e)
            # In the window only moves with admitted endpoints are used.
            if min(v, w) >= 0:
                z = (-1)**int((a*b % 16) == 3)
                assert z**v*z**j == z**e
    print("Unit products, reciprocal valuations and signed coefficients passed.")


def test_words():
    for h in range(1, 6):
        for k in range(h+1):
            a = sign_table(2**h, 2**k)
            g = block_kernel(a)
            report = blocks(h, k)
            column_means = list(map(average, zip(*a)))
            assert all(average(r) == report["single moment"] for r in a)
            assert average(c == 1 for c in column_means) == report["pointer identity"]
            assert average(c*c for c in column_means) == report["shared J"]
            assert average(x for row in g for x in row) == report["shared J"]
            assert average((x-report["shared J"])**2 for row in g
                           for x in row) == report["squared leakage"]
            assert all(g[i][j] == (1 if i == j else report["different classes (if present)"])
                       for i, j in product(range(len(a)), repeat=2))
            if k == h:
                assert report["shared J"] == report["fresh"]
                assert (2**h-1)*report["squared leakage"] == (1-report["shared J"])**2
    a = sign_table(8, 8)
    for mask in product((0, 1), repeat=8):
        values = [prod(a[i][j]**x for i, x in enumerate(mask)) for j in range(8)]
        assert average(values) == 1-Q(sum(mask), 4)
    assert blocks()["shared J"] == Q(9, 16)
    print("Two to 32 pointer words, 256 parity patterns and the sharp norm bound passed.")


def test_lower_and_moments():
    # All possible three-position, four-word sign tables, including zero means.
    for digits in product((1, -1), repeat=12):
        rows = [digits[j:j+4] for j in range(0, 12, 4)]
        if len(set(map(sum, rows))) != 1:
            continue
        m = average(rows[0])
        k = list(map(average, zip(*rows)))
        b = Q(k.count(1), 4)
        j = average(x*x for x in k)
        g = block_kernel(rows)
        scalar = len({x for row in g for x in row}) == 1
        assert scalar == (j == 1) == (len(set(rows)) == 1)
        assert lower(m, b) <= j <= 1 and b <= (1+m)/2
        assert abs(1-j) <= max(abs(x-j) for row in g for x in row)
        if m:
            rank_one = all(x*x == 1 for row in g for x in row)
            assert rank_one == scalar
        moments = [average(x**d for x in k) for d in range(9)]
        for n in range(5):
            measured = sum(comb(n, a)*comb(n-a, c)*moments[a+c] /
                           (4**(a+c)*2**(n-a-c))
                           for a in range(n+1) for c in range(n-a+1))
            assert measured == average(((1+x)/2)**n for x in k) >= b
    print("All 4096 sign tables screened for scalar rigidity, bounds and moment recovery.")


def test_region():
    # Finite version of the rotation in equation (9), with eight pointer points.
    for yes in range(9):
        for fixed in range(yes+1):
            r = 8-fixed
            for step in range(5):
                a, b, u = Q(yes, 8), Q(fixed, 8), Q(step, 4)
                result = region(a, b, u)
                if r == 0:
                    assert result["actual pointer"] == result["shared J"] == 1
                    continue
                base = [1]*(yes-fixed)+[-1]*(8-yes)
                rows = [[1]*fixed+base]*(r*step)
                for i in range(r):
                    rows += [[1]*fixed+base[i:]+base[:i]]*(4-step)
                assert all(row.count(1) == yes for row in rows)
                means = list(map(average, zip(*rows)))
                assert average(x*x for x in means) == result["shared J"]
                assert Q(means.count(1), 8) == result["actual pointer"]
    print("All sign-law atoms and reserved branches on eight points passed at five rotations.")


def test_laws():
    a, b = laws()
    for law in (a, b):
        assert sum(law.values()) == 1
        for i in range(3):
            assert sum(w for s, w in law.items() if s[i] > 0) == Q(5, 8)
        for row in law:
            other = tuple(-x for x in row)
            assert a[row]+a[other] == b[row]+b[other]
    for ps in product(range(-5, 6), repeat=3):
        for circle in (False, True):
            x, y = response(a, ps, circle), response(b, ps, circle)
            if not sum(ps) or 0 in ps or (not circle and not sum(ps) % 2):
                assert x == y
            for val in (x, y):
                assert (16*val).denominator == 1
    for circle, values in [(False, (Q(-1, 2), -1, Q(7, 32))),
                           (True, (Q(1, 16), 0, Q(39, 64)))]:
        out = neutral((1, 1, 1), circle)
        assert (out["law A"], out["law B"], out["shared J"]) == values
        assert (out["identity A"], out["identity B"]) == (Q(1, 16), 0)
    print("Complementary-pattern weights and 1331 triples for both phase models passed.")


def test_concentration():
    for k in range(4):
        n = 2**k
        for m in (Q(0), Q(-1, 2), Q(3, 4)):
            law = {r: prod((1+m*x)/2 for x in r)
                   for r in product((1, -1), repeat=n)}
            j = sum(w*average(r)**2 for r, w in law.items())
            g = [[sum(w*r[x]*r[y] for r, w in law.items())
                  for y in range(n)] for x in range(n)]
            out = resolution(k, m)
            assert j == out["shared J"]
            assert average((v-j)**2 for row in g for v in row) == out["squared leakage"]
            assert max(abs(v-j) for row in g for v in row) == out["uniform leakage"]
    print("Independent signs inside a single pointer and collision formulas passed.")


if __name__ == "__main__":
    test_units()
    test_words()
    test_lower_and_moments()
    test_region()
    test_laws()
    test_concentration()
