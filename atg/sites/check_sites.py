"""Independent finite checks for Note 50. Run with python3 check_sites.py."""
from fractions import Fraction as Q
from itertools import product
from math import isclose, log, log1p
from sites import cost, device, entropy, exchange, gram, rank, table_stats


def pointer_checks():
    rows, law = device()
    g = gram(rows, law)
    assert rank(g) == 8
    assert all(x == (1 if i == j else Q(1, 2))
               for i, row in enumerate(g) for j, x in enumerate(row))
    assert table_stats(rows, law)["variance"] == Q(21, 32)
    assert table_stats(rows, law)["shared J"] == Q(9, 16)
    total = 0
    for i, j, k, l in product(range(8), repeat=4):
        x, y, change = exchange(i, j, k, l).values()
        assert (x, y) == (g[i][j] * g[k][l], g[k][j] * g[i][l])
        a, b, c = exchange(i, j, k, l, one=True).values()
        odd = sum((i, j, k, l).count(t) % 2 for t in range(8))
        assert a == b == 1 - Q(odd, 4) and c == 0
        total += change**2
    assert total / 8**4 == Q(147, 16384)
    assert tuple(exchange().values()) == (1, Q(1, 4), Q(3, 8))
    print("All 4,096 four-class settings passed for each repetition rule.")

    # Construct the retained signed table, independent return and third-site cut.
    z, independent, third = [], [], []
    for i in range(8):
        third.append([rows[i][t] * rows[j][t] * law[t]
                      for j, t in product(range(8), repeat=2)])
        for t in range(8):
            z.append([law[t] * (t == u) * rows[i][t] * rows[j][u]
                      for j, u in product(range(8), repeat=2)])
            independent.append([law[t] * (t == u) * g[i][j]
                                for j, u in product(range(8), repeat=2)])
    assert (rank(z), rank(independent), rank(third)) == (8, 64, 8)
    for array in (z, independent):
        for i, j in product(range(8), repeat=2):
            assert sum(array[8*i+t][8*j+u] for t, u in product(range(8), repeat=2)) == g[i][j]
    # A repeated word supplies one rank-eight array even at two trials.
    together = [[rows[i][t] * rows[k][t] for t in range(8)]
                for i, k in product(range(8), repeat=2)]
    assert rank(gram(together, law)) == 8
    for n, b, ret in product(range(1, 19), range(19), [False, True]):
        s, r, d, bits, rate = cost(n, b, ret).values()
        assert (d-1)*s < r <= d*s
        assert 2**bits == d and rate == Q(bits, n)
        assert bits == 3 * (n if ret else max(0, n-b))
    print("Retained and returned ranks, the third-site cut and exact copies passed.")


def sign_checks():
    expected = {"common": (Q(3, 4), 1, 2, 1, 0, 1),
                "identity": (1, 1, 1, 1, 0, 1), "twist": (0, 1, 2, 0, 0, 1),
                "words": (Q(3, 4), 8, 8, Q(9, 16), Q(21, 32), 8)}
    for kind in expected:
        assert tuple(table_stats(*device(kind)).values()) == expected[kind]
    # An exhaustive family including nonconstant and zero means.
    for flat in product((-1, 1), repeat=12):
        rows = [flat[i:i+4] for i in (0, 4, 8)]
        m, r, anchored, j, v, minimal = table_stats(rows, [Q(1, 4)]*4).values()
        patterns = {tuple(x[t]*y[t] for x in rows for y in rows) for t in range(4)}
        assert minimal == len(patterns)
        assert (v == 0) == (r == 1) == (minimal == 1)
        assert (anchored == 1) == all(len(set(row)) == 1 for row in rows)
        assert 0 <= v <= 1 - j**2
        assert (j == 1) == (len(set(rows)) == 1)
        if m != "varies":
            assert 2*m*m*(1-j) <= v
            assert (abs(m) == 1) == (anchored == 1)
            if m:
                assert (r == 1) == (j == 1)
    print("All 4,096 three-by-four sign tables passed the rank and variance tests.")


def entropy_checks():
    for k, e in product((2, 3, 4), [Q(0), Q(1, 64), Q(1, 3), Q(1, 2), Q(1)]):
        n = 2**k
        weights = [Q(1) - e] + [e / n] * n
        active = [t-1 for t, w in enumerate(weights) if w]
        weights = [w for w in weights if w]
        rows = [[1 - 2*(i == t) for t in active] for i in range(n)]
        matrix = gram(rows, weights)
        stats = table_stats(rows, weights)
        for delta in (Q(1, 16), Q(1, 4), Q(7, 16)):
            calc = entropy(k, e, delta)
            for key in ("balanced rank", "rank with idle", "variance", "one-step mean", "shared J"):
                assert stats[key] == calc[key]
            # Diagonalize the two middle levels explicitly for each class pair.
            def relative(x):
                u = float(delta**2 * x)
                return (2/9)*sum((1+t)*log1p(t) for t in (-u, u))
            gap = sum(relative(1) - relative(x) for row in matrix for x in row) / n**2
            assert isclose(gap, calc["loss in nats"], abs_tol=2e-15)
            assert calc["lower bound in nats"] <= calc["loss in nats"] <= calc["upper bound in nats"]
            assert isclose(calc["label entropy in bits"],
                           -sum(float(x)*log(x, 2) for x in weights), abs_tol=3e-14)
    for k in range(2, 25):
        tiny = entropy(k, Q(1, 2**64))
        assert 0 < tiny["loss in nats"] < 1e-20 and tiny["unassisted bits"] == k
    print("Two-level spectra, entropy bounds and dilution limits passed.")


def shallow_checks():
    # Real coordinates are exp(-depth), multiplied by q and 1/q.
    # Between 1 and 2 in the inverse coordinate, every finite section is full.
    def phase(x, y):
        return -1 if x*y > Q(1, 2) and x*x > Q(2, 3) else 1
    q = Q(3, 2)
    x, y = Q(13, 20), Q(9, 10)
    assert Q(1, 2) < x*y < 1 and q*x < 1 and y/q < 1
    assert phase(x, y) * phase(q*x, y/q) == -1
    assert 2*x > 1 and 2*y > 1
    x = Q(8, 15)
    assert phase(x, y) * phase(q*x, y/q) == 1
    print("Both endpoint signs of the 3/2 arrow occur in the window.")


if __name__ == "__main__":
    pointer_checks()
    sign_checks()
    entropy_checks()
    shallow_checks()
