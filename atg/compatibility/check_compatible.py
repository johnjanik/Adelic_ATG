"""Independent finite checks for Note 44. No verification of infinite limits."""
from fractions import Fraction as F
from itertools import product
from math import cos, exp, isclose, sin, sqrt
from cmath import exp as cexp
from collections import Counter

from compatible import band, extension_mix, field, lower, threshold


def signs():
    for n in range(2, 13):
        counts = Counter()
        for values in product([-1, 1], repeat=n):
            # Average over all ordered distinct pairs in the permutation orbit.
            total = sum(x*y for i, x in enumerate(values)
                        for j, y in enumerate(values) if i != j)
            counts[F(total, n*(n-1))] += 1
        lo = min(counts)
        assert lo == lower(n) and max(counts) == 1
        assert sum(k*v for k, v in counts.items()) == 0
        assert min((1+x)/2 for x in counts) == (1+lo)/2
        for i in range(25):
            a = F(i, 24)
            possible = [F(j, 12) for j in range(i-12, 13)]
            for b in possible:
                answer = threshold(n, a, b)
                assert answer["extends to n arms"] == (lo <= b)
                if b < lo:
                    continue
                common, share = extension_mix(n, a, b)
                assert 0 <= common <= 1 and 0 <= share <= 1
                same = common + (1-common)*(1+lo)/2
                # Given equal signs, sharing an off-three phase yields the atom.
                assert same*share == a
                assert 2*same - 1 == b
            assert max(max(-b, 0) for b in possible) == max(0, 1-2*a)


def phase_moments():
    # Average nontrivial powers of a fourth root of unity at two. The choices
    # in the sum are exactly the three branches of the phase law (7).
    for a, b in [(F(1, 8), -F(3, 4)), (F(1, 8), F(3, 4)),
                 (0, F(-1)), (F(1, 2), F(0)), (1, F(1))]:
        for j, k in product(range(-3, 4), range(-5, 6)):
            alpha = (1 + b)/2 - a
            beta = (1 - b)/2
            val = float(a) + sum((1j**p)**j * float(alpha + beta*(-1)**(k % 2))
                                  for p in range(4))/4
            assert val == (a if j else (b if k % 2 else 1))
    n, length, b = 3, 6, F(-3, 4)
    # Count overlap with the shift and the diagonal contribution slot by slot.
    slots = set(range(length))
    overlap = len(slots.intersection(s+1 for s in slots))
    value = sum(F(1) if i == j else b*F(overlap**2, length**2)
                for i, j in product(range(n), repeat=2))
    assert value == -F(1, 8)
    assert threshold(n, F(1, 8), b)["required square expectation"] == value
    assert 3*F(25, 32) - 6*F(3, 4) == -F(69, 32)


def bands():
    for L in (1, 4, 13, 40, 121, 364, 1093):
        # Find the unique power of two directly by integer bit lengths.
        scales = []
        for k in range(-L, L+1):
            val = F(3)**k
            j = 1 + val.denominator.bit_length() - val.numerator.bit_length()
            if val * F(2)**j < 2:
                j += 1
            q = val * F(2)**j
            assert 2 <= q < 4
            if j == 0:
                assert q == 3
            scales.append((F(1, 8), F(1, 8)) if j else (F(3, 4), F(-3, 4)))
        d = len(scales)
        data = band(L)
        assert data["labels"] == d
        assert isclose(sqrt(sum((x-y)**2 for x, y in scales)/d), data["band difference"])
        for sign in (0, 1):
            assert isclose(sqrt(sum(x[sign]**2 for x in scales)/d), data["each norm"])


def gaussian():
    # A direct two-level fluctuation test. Each copy is a fair +/-1 with
    # an independent multiplicative sign of mean a. Use exact characteristic
    # functions to compare with (19) on a mixed matrix element.
    for a in [0, F(1, 8), F(1, 2), F(3, 4), 1]:
        for x in (.25, .5, 1, 2, 3):
            vals = field(a, x*x)
            assert isclose(vals["output operator norm"]*exp(-(a*x)**2/2),
                           vals["vacuum mean"])
            assert (vals["output operator norm"] >= vals["threshold norm"]) == (a >= .5)
            for y in (-1.0, .5):
                n = 1000000
                one = sum((1+a*r)*cos((y + r*x)/sqrt(n))/2 for r in (-1, 1))
                measured = one**n
                limit = vals["output operator norm"]*exp(-(y + a*x)**2/2)
                assert abs(measured - limit) < 2e-6
    # The coherent response (23) for one commuting direction.
    for n in (10000, 100000):
        f, g = .75, 1.2
        one = cos(g/sqrt(n)) + 1j*f*sin(g/sqrt(n))/sqrt(n)
        assert abs(one**n - cexp(-g*g/2 + 1j*f*g)) < 1/n


if __name__ == "__main__":
    for check in (signs, phase_moments, bands, gaussian):
        check()
        print(check.__name__, "passed")
