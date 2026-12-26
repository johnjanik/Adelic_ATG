"""Independent finite checks for the calculations in Note 31. No dependencies."""

from cmath import exp
from fractions import Fraction as F
from itertools import permutations, product
from math import pi, sqrt

from duality import digit_swap, digits, probe, sign, window


def check_windows():
    count = 0
    for length in range(1, 33):
        for b in range(1, length+1):
            if length % b:
                continue
            rows = window(length, b)
            for i, row in enumerate(rows):
                assert abs(sum(row)-1) < 1e-12
                for j, z in enumerate(row):
                    assert abs(z-(b/length if (i-j) % b == 0 else 0)) < 1e-12
            assert abs(sum(row[i] for i, row in enumerate(rows))-b) < 1e-11
            count += 1
    for a in range(1, 20):
        for b in range(1, 20):
            q, support, bound = probe(a, b, 2)
            assert support == F(sum(a*x % b == 0 for x in range(b)), b)**2
            assert 0 <= bound <= 1 and (bound > 0) == (q < 2)
    print(f"{count} finite Fourier windows, traces and 361 rational supports passed.")


def product_matrix(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]


def difference(a, b):
    return max(abs(x-y) for ar, br in zip(a, b) for x, y in zip(ar, br))


def check_extension():
    # V interchanges 1 and -1 on nine integral labels. Extend V-I by its
    # Fourier conjugate on the orthogonal space. Both terms are rank one.
    n = 81
    r = range(n)
    fourier = [[exp(-2j*pi*((i*j) % n)/n)/sqrt(n) for j in r] for i in r]
    v = [int(i == 9)-int(i == 72) for i in r]
    w = [sum(x*y for x, y in zip(row, v)) for row in fourier]
    identity = [[int(i == j) for j in r] for i in r]
    u = [[identity[i][j]-v[i]*v[j]-w[i]*w[j].conjugate() for j in r] for i in r]
    assert difference(product_matrix(u, u), identity) < 1e-12
    assert max(abs(u[i][j]-u[j][i].conjugate()) for i in r for j in r) < 1e-12
    error = difference(product_matrix(u, fourier), product_matrix(fourier, u))
    assert error < 1e-12
    perm = (0, 8, 2, 3, 4, 5, 6, 7, 1)
    for i in range(9):
        assert all(abs(u[9*i][j]-int(j == 9*perm[i])) < 1e-12 for j in r)
    assert (perm[1]-perm[4]) % 3 and (perm[0]-perm[3]) % 3 == 0
    character = [exp(2j*pi*(i % 9)/9) for i in r]
    for b in (1, 3, 9):
        indices = range(0, n, 9//b)
        moved = [[sum(u[i][k]*u[k][j] for k in indices) for j in r] for i in r]
        defect = max(abs(moved[i][j]*(character[i]-character[j])) for i in r for j in r)
        assert (defect > 1e-6) == (b == 3)
    print(f"81-state unitary passed. Max Fourier commutator entry {error:.2g}. "
          "Transformed character test fails exactly at b = 3.")


def check_pairing():
    for m in range(2, 9):
        r = range(m)
        seen = {perm for perm in permutations(r)
                if all((perm[x]*perm[y]-x*y) % m == 0 for x in r for y in r)}
        expected = {tuple(a*x % m for x in r) for a in r if (a*a-1) % m == 0}
        assert seen == expected
    print("Pairing-preserving permutations agree with the orthogonal group through modulus 8.")


def check_digits():
    for p, h in product((2, 3, 5, 7), range(2, 5)):
        before, after = digits(p, h)
        assert (before[3], after[3]) == (h, h+1) and before[4] > after[4]
        for z in range(p**(h+1)):
            out = digit_swap(z, p, h)
            assert (z-out) % p**(h-1) == 0 and digit_swap(out, p, h) == z
            assert 0 <= out < p**(h+1)
    print("Unit-cylinder digit changes preserve the tested prefix and alter the distance.")


def binary_sign(y, a, b):
    if y == 0:
        return 1
    # The lowest set bit is 2^v. Zero sorts last.
    low = lambda x: x & -x if x else float("inf")
    if low(y) <= min(low(a), low(b)):
        e = (a//low(y)) % 2
    else:
        z, other = (a, b) if low(a) <= low(b) else (b, a)
        t = low(z)
        e = ((other//t)*pow(z//t, -1, 4) % 4)//2
    return 1-2*e


def check_binary_sign():
    prev = None
    for bits in range(1, 6):
        m = 2**bits
        r = range(m)
        table = {}
        for y in r:
            balance = 0
            for a, b in product(r, repeat=2):
                s = binary_sign(y, a, b)
                balance += s
                table[y, a, b] = (s*y % m, a, b)
            if y:
                assert balance == 0
        assert len(set(table.values())) == m**3
        for inputs, outputs in table.items():
            if prev:
                assert prev[tuple(x % (m//2) for x in inputs)] == tuple(
                    x % (m//2) for x in outputs)
            for c in (0, 2, 3, -1):
                assert table[tuple(c*x % m for x in inputs)] == tuple(c*x % m for x in outputs)
        prev = table
    print("Binary two-seed law, homogeneity and compatible permutations passed through 32.")


def ternary_pair(y, z):
    def leading(t):
        while t % 3 == 0:
            t //= 3
        return t % 3
    s = 1 if not y or not z or leading(y) == leading(z) else -1
    return (s*y % 3, s*z % 3)


def check_sign():
    mean, square, change, defect = sign()
    assert (mean, square) == (F(1, 9), F(659, 9477))
    assert (change, defect) == (F(788, 9477), F(788, 1053))
    assert ternary_pair(1, 3) != ternary_pair(1, 6)
    assert ternary_pair(1, 4) == ternary_pair(1, 7)
    n = 27
    grid = list(product(range(n), repeat=2))
    out = {(i, j): ternary_pair(i, j) for i, j in grid}
    # Enumerate every difference and every origin. Two origins are then
    # independent given the difference, so count both verdict orders.
    flips = total = 0
    for a, b in grid:
        agree = sum(out[i, j] == out[(i+a) % n, (j+b) % n] for i, j in grid)
        flips += 2*agree*(len(grid)-agree)
        total += agree
    rate = F(flips, len(grid)**3)
    assert F(total, len(grid)**2) == mean
    assert abs(rate-change) < F(1, n*n)
    print(f"Ternary comparison mod 27 gives {float(rate):.6%} vs {float(change):.6%} "
          "for the infinite model.")


if __name__ == "__main__":
    check_windows()
    check_extension()
    check_pairing()
    check_digits()
    check_binary_sign()
    check_sign()
