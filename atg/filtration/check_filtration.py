"""Finite checks for Adelic ATG 30, using Python's standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import log

from filtration import source, sign, compare, agree, moments, bound


def source_test():
    for m in range(2, 32):
        for j in range(1, 30):
            b = m*j
            for h in range(m):
                copies, cutoff = source(m, b, h)
                assert list(copies) == [x for x in range(b) if x % m == h]
                assert abs(cutoff - log((b+1)/b)) < 1e-14
                assert (j == 1) == (cutoff == source(m, m, h)[1])
    print("Translated source classes checked for all m through 31 and 29 multiples.")


def additive_test():
    # The quotient of (Z/N)^2 by the kernel of (x,y) -> x+2y.
    for n in range(2, 20):
        for m in range(1, n+1):
            if n % m:
                continue
            image = {(m*x+2*m*y) % n for x, y in product(range(n), repeat=2)}
            assert image == {x for x in range(n) if x % m == 0}
            # Averaging over the fiber of a given sum yields a law depending
            # only on the output sum mod m, as required by (4).
            for value in range(n):
                counts = Counter(((value-2*y) % m, y % m) for y in range(n))
                assert len(counts) == m and set(counts.values()) == {n//m}
                assert all((i+2*j-value) % m == 0 for i, j in counts)
    # The orbit partitions of the simultaneous sign (x,y) -> (-x,-y).
    for p, m in product((2, 3, 5), range(2, 10)):
        def orbit(x, n):
            return {x, tuple((-a) % n for a in x)}
        for x in product(range(m*p), repeat=2):
            finer = orbit(x, m*p)
            coarse = orbit(tuple(a % m for a in x), m)
            reduction = Counter(tuple(a % m for a in y) for y in finer)
            assert set(reduction) == coarse and len(set(reduction.values())) == 1
            assert Q(len(finer), len(coarse)*p*p).denominator in {1, p, p*p}
    print("Additive quotients and sign orbit refinements checked at 2, 3 and 5.")


def two_depth_test():
    # Two depth boxes. The smaller box knows the class 0 mod 2, the extra
    # layer initially knows only 0 mod 4. The two-copy test links the boxes.
    inputs = list(product(range(2), range(4)))
    survivors = []
    for z in product(range(2), repeat=8):
        if sum(z) != 4 or z[0] or z[2] or z[4]:
            continue
        def out(t, x):
            return z[4*t+x % 4]
        if all((out(t,x)==out(u,y)) == (out(t,x+1)==out(u,y+1))
               for (t,x),(u,y) in product(inputs, repeat=2)):
            survivors.append(z)
    assert survivors == [(0,1,0,1,0,1,0,1)]
    print("Two depth boxes and all 256 binary observations leave only parity.")


def permutation_test():
    # Four input classes in (Z/2)^2 below the 8 fine points (Z/4)x(Z/2).
    # A uniform output is specified by an ordered partition into four pairs.
    x = list(product(range(4), range(2)))
    m = 4
    tested = passing = 0
    for pr in permutations(range(8)):
        if any(pr[i] > pr[i+1] for i in range(0, 8, 2)):
            continue
        f = {x[u]: i//2 for i, u in enumerate(pr)}
        p = [[0]*m for _ in range(m)]
        sets = []
        for (i,j), value in f.items():
            p[2*(i % 2)+j][value] += 1
        e = 1 - Q(max(sum(p[i][a] for i, a in enumerate(perm))
                      for perm in permutations(range(m))), 8)
        a = Q(16 - sum(v*v for row in p for v in row), 64)
        assert m*a/2 <= e <= m*a
        for dx, dy in x:
            count = sum(f[i,j]==f[(i+dx)%4,(j+dy)%2] for i,j in x)
            sets.append(count)
        delta = Q(sum(c*(8-c) for c in sets), 8**3)
        if f[0,0] == f[2,0] == 0:
            assert e <= m*m*delta
            if not delta:
                assert e == 0
                passing += 1
        tested += 1
    assert (tested, passing) == (2520, 6)
    print("2,520 balanced partitions checked, 6 pass both the zero-class and translation tests.")


def finite_rate(h):
    # Direct enumeration of x and x+d for each increment d. Truncate to h
    # ternary digits and arbitrarily set the unknown leading digit at zero
    # to one. The two coordinates are sampled independently.
    n = 3**h
    def encode(x):
        u = x
        while u and u % 3 == 0:
            u //= 3
        return (x % 3 != 0, (u % 3) or 1)
    alphabet = list(map(encode, range(n)))
    counts = Counter()
    for shift in range(n):
        table = Counter(zip(alphabet, alphabet[shift:] + alphabet[:shift]))
        counts[tuple(sorted(table.items()))] += 1
    total = 0
    for (rows, mult_y), (cols, mult_z) in product(counts.items(), repeat=2):
        num = 0
        for ((y0,y1), i), ((z0,z1), j) in product(rows, cols):
            if (y0[0]*z0[1], z0[0]*y0[1]) == (y1[0]*z1[1], z1[0]*y1[1]):
                num += i*j
        total += mult_y*mult_z*2*num*(n*n-num)
    return Q(total, n**6)


def sign_test():
    assert compare(1,3,1,6,0,1) == (((1,0),(2,0)), ((1,1),(1,1)))
    assert sign(0,2) == (0,2)
    assert agree(0,0) == 0 and agree(1,1) == Q(19,27)
    mean, square = moments()
    rate = 2*(mean-square)
    assert (mean, square, rate) == (Q(1,9), Q(659,9477), Q(788,9477))
    for h in (2, 4, 6, 8):
        truncated = finite_rate(h)
        # Unknown digits matter only if one of 8 scalar coordinates in
        # the pair and its translate vanishes to the chosen precision.
        assert abs(rate-truncated) <= Q(8,3**h)
        print(f"Ternary digits {h}   enumerated {float(truncated):.8%}   limit {float(rate):.8%}")
    result, b = bound(3, 2, 1e-6)
    assert 0.217 < result < 0.218 and b == 36
    assert bound(3, 2, 0) == (0, None)


if __name__ == "__main__":
    source_test()
    additive_test()
    two_depth_test()
    permutation_test()
    sign_test()
    print("All checks passed.")
