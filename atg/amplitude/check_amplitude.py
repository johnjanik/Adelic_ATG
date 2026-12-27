"""Finite checks for Adelic ATG Note 45. No validation of continuum limits."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm, prod

from amplitude import band, height, multiplier, remainder, replica


def bands():
    for L in (4, 8, 12, 40, 364, 3280):
        # Produce the unique label in [2,4) without logarithm rounding.
        labels = set()
        first, second = [], []
        for k in range(-L, L+1):
            val = F(3)**k
            j = 1 + val.denominator.bit_length() - val.numerator.bit_length()
            if val*F(2)**j < 2:
                j += 1
            q = val*F(2)**j
            assert 2 <= q < 4
            labels.add(q)
            first.append(F(1, 4) if k else F(1))
            second.append(F(int(k % 4 == 0)))
        data = band(L)
        assert data["labels"] == len(labels) == 2*L+1
        for values, name in [(first, "quarter"), (second, "projection")]:
            assert data["common mean"] == sum(values)/len(values)
            assert data[name+" squared deviation"] == (
                sum((x-F(1, 4))**2 for x in values)/len(values))
    assert list(band(40).values()) == [81, F(7, 27), F(1, 144), F(83, 432)]


def table_checks():
    for r in (1, 2, 4, 8):
        a = F(1, 2**r)
        # Primes 2, 3 and 5. Only the middle site acts.
        cells = list(product(range(-2, 3), repeat=3))
        table = {x: a if x[1] else F(1) for x in cells}
        for x in cells:
            assert table[x] == prod(table[tuple(x[i] if j == i else 0
                                                for j in range(3))]
                                    for i in range(3))
        for n in range(1, 7):
            diag = [prod(a if s else F(1) for s in word)
                    for word in product((0, 1), repeat=n)]
            inv = [F(1, v) for v in diag]
            den = lcm(*(v.denominator for v in diag))
            assert max(inv) == den == 2**(r*n)
            assert all(x*y == 1 for x, y in zip(diag, inv))
            for k in range(1, r*n+r+5):
                data = height(r, n, k)
                assert data["exact diagonal height in bits"] == den.bit_length()-1
                eps = F(1, 2**k)
                # Search for the first grid which admits every target.
                # Adding any multiple of 2^k preserves this grid.
                h = next(h for h in range(r*n+1)
                         if all(abs(v - F(round(v*2**h), 2**h)) <= eps
                                for v in set(diag)))
                assert data["minimum total entry height for the column"] == h
                truncated = [v if v > eps else F(0) for v in diag]
                assert max(abs(x-y) for x, y in zip(diag, truncated)) <= eps
                assert lcm(*(v.denominator for v in truncated)) == 2**h
                assert data["operator lower bound with errors"] <= h
                assert data["operator upper bound with errors"] == h
    # A rank-two obstruction to the product-input test of Theorem 2.
    for b in [F(3, 4), F(-3, 4)]:
        assert F(1, 8)*(1-b) != 0


def grid_checks():
    for bits in range(5):
        h = F(1, 2**bits)
        grid = list(range(-2**bits, 2**bits+1))
        for i in range(2**bits):
            for d in (2, 3, 5, 8, 15):
                # Actual coefficients of the roots-of-unity mixture on a period.
                vals = [h*(i + int(j == 0)) for j in range(d)]
                a = sum(vals)/d
                assert remainder(a, bits) == sum((v-a)**2 for v in vals)/d
                # No two grid points bracketing the same mean do better.
                assert all((a-x*h)*(y*h-a) >= remainder(a, bits)
                           for x, y in product(grid, repeat=2) if x*h <= a <= y*h)
    assert remainder(F(1, 4), 1) == F(1, 16)
    assert remainder(F(1, 4), 2) == remainder(1, 0) == 0


def phase_checks():
    # Three branches of the controlled shift on page 15. The pointer
    # difference is the unit vector (1,-1,0,...)/sqrt(2).
    B, size = 16, 37
    for k in range(-B, B+1):
        point = [1]+[0]*(size-1)
        diff = [1, -1]+[0]*(size-2)
        branches = [1]
        for v in (point, diff):
            branches.append(F(sum(x*v[(i+k) % size] for i, x in enumerate(v)),
                              sum(x*x for x in v)))
        for sign, weights in [(1, (1, 7, 0)), (-1, (1, 3, 4))]:
            avg = sum(w*x for w, x in zip(weights, branches))/8
            assert avg == multiplier(10, k, sign)
    # Fourier coefficients of F_8 from ordered pairs. Circle convolution
    # squares them. Shift the density and add the four cosine corrections.
    a, t = F(1, 128), F(3, 4)
    counts = Counter(i-j for i, j in product(range(8), repeat=2))
    assert 1-a-t-16*a == F(15, 128)
    for k in range(-B, B+1):
        g = F(counts[k], 8)**2
        c = a + int(k == 0)*(1-a-t)
        plus = c+t*g
        minus = c + t*g*(-1)**(k % 2) - 2*a*int(abs(k) in (1, 3, 5, 7))
        assert plus == multiplier(3, k, 1)
        assert minus == multiplier(3, k, -1)
        assert plus == abs(minus)
    for n, length, target, den in [(3, 16, -F(2271, 32768), 256),
                                   (10, 20, -F(49, 320), 8)]:
        for sign in (-1, 1):
            coeff = [multiplier(n, k, sign) for k in range(-B, B+1)]
            assert lcm(*(v.denominator for v in coeff)) == den
            b = coeff[B+1]
            for size in (1, 2, 6, length, 64):
                slots = set(range(size))
                overlap = len(slots.intersection(x+1 for x in slots))
                square = sum(F(1) if i == j else b*F(overlap**2, size**2)
                             for i, j in product(range(n), repeat=2))
                data = replica(n, size, sign)
                assert data["required expectation of a square"] == square
                assert data["this probe rules out extension"] == (square < 0)
                if sign == -1 and size == length:
                    assert target == square
                if sign == 1:
                    assert square >= n


if __name__ == "__main__":
    for check in (bands, table_checks, grid_checks, phase_checks):
        check()
        print(check.__name__, "passed")
