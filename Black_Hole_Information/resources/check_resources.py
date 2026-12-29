"""Finite checks for BHI-10. The general arguments are in the manuscript."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, isqrt, lcm, log
from pathlib import Path
import csv
import numpy as np
from numpy.testing import assert_allclose
import resources as study
import carrier


def close(a, b):
    assert_allclose(a, b, rtol=1e-8, atol=1e-9)


def project(a):
    u, d, _ = np.linalg.svd(a, full_matrices=False)
    b = u[:, d > 1e-8]
    return b @ b.T


def distance(a, b):
    return abs(np.linalg.eigvalsh(a - b)).sum() / 2


def outer(a):
    x = a.ravel()
    return np.outer(x, x.conj())


def choi(ops, root):
    return sum(outer(a @ root) for a in ops)


def channels(q, l):
    k = q // 2
    words = list(combinations(range(q), k))
    X = np.array([[int(i in w) for i in range(q)] for w in words])
    d = len(X)
    I = np.eye(d)
    P = project(
        np.array(
            [[int(set(j) <= set(w)) for j in combinations(range(q), l)] for w in words]
        )
    )
    Q = I - P
    r = comb(q, l) / d
    close(P @ P, P)
    close(P.diagonal(), r)
    probe = study.previous.GAMMA ** (2 * (k - X @ X.T)) / d
    w, U = np.linalg.eigh(probe)
    root = (U * np.sqrt(w)) @ U.T
    t = np.trace(Q @ probe)
    close(t, study.previous.hiding(q, l)["probe_tail"])
    close(P @ probe, probe @ P)
    eye = I / np.sqrt(d)
    ops = [P] + [np.outer(u, u) / np.sqrt(1 - r) for u in Q]
    close(sum(x @ x for x in ops), I)
    if r < 0.5:
        assert np.linalg.matrix_rank(np.array([a.ravel() for a in ops])) == d + 1
    # Exact sum of rational squares by binary expansion of the numerator product.
    f = Fraction(d, d - comb(q, l))
    z = [
        Fraction(1 << (j // 2), f.denominator)
        for j, bit in enumerate(bin(f.numerator * f.denominator)[:1:-1])
        if bit == "1"
        for _ in range(1 + j % 2)
    ]
    assert sum(c * c for c in z) == f
    if q <= 5:
        A = choi(ops, root)
        assert distance(A, outer(root)) <= np.sqrt(t * (2 - t)) + 1e-9
        D = sum(outer(np.outer(v, v)) for v in I) / d
        assert distance(choi(ops, eye), D) <= np.sqrt(1 - (1 - r) ** 3) + 1e-9
        V = np.vstack([np.zeros_like(P), *ops])
        J = np.zeros_like(V)
        J[:d] = I
        W = np.eye(len(J)) - (J - V) @ (J - V).T
        close(W @ J, V)
        close(W @ W, np.eye(len(J)))
    # The two conjugate compressions in the lower bound.
    if q >= 5 and l >= 1:
        sel = [i for i, x in enumerate(X) if x[0] == 1 and x[1] == 0]
        alt = [words.index(tuple(sorted({1} | (set(words[i]) - {0})))) for i in sel]
        minus = (I[:, sel] - I[:, alt]) / np.sqrt(2)
        plus = (I[:, sel] + I[:, alt]) / np.sqrt(2)
        close(minus.T @ P @ plus, 0)

        def phi(A):
            return sum(b @ A @ b for b in ops)

        A = np.outer(minus[:, 0], plus[:, -1])
        close(phi(A - A.T), P @ (A - A.T) @ P)
        close(minus.T @ phi(A - A.T) @ plus, minus.T @ P @ A @ P @ plus)
    # Test every mask at small sizes and an exchange operator.
    L = np.zeros_like(P)
    for j, S in enumerate(words):
        if 0 in S and 1 not in S:
            L[words.index(tuple(sorted(set(S) - {0} | {1}))), j] = 1
    for h in sorted({1, k}):
        signs = []
        shield = []
        for S in combinations(range(q), h):
            Z = np.diag((-1.0) ** (h - X[:, S].sum(axis=1)))
            B = project((I - Z) @ P)
            R = (I - Z) / 2 - B
            T = I - 2 * R
            close(R @ R, R)
            close(T @ P, P)
            close(T @ T, I)
            assert np.linalg.norm(T - Z) ** 2 <= 4 * r * d + 1e-8
            phase = (3 + 1j) / (3 - 1j)
            A = I + (phase - 1) * R
            close(
                (A @ L @ A.conj().T + A.conj().T @ L @ A) / 2, 0.9 * L + 0.1 * T @ L @ T
            )
            signs.append(Z)
            shield.append(T)
        g = 4 * h * (q - h) / (q * (q - 1))
        close(sum(V @ L @ V for V in signs) / len(signs), (1 - g) * L)
        F = sum(V @ L @ V for V in shield) / len(shield)
        raw = 1 - np.sum(L * F) / np.sum(L * L)
        ret = 1 - np.sum(F * F) / np.sum(L * L)
        eta = 1 - np.mean([V.diagonal() ** 2 for V in shield])
        assert (
            abs(raw - g) <= 4 * np.sqrt(r) + 1e-9
            and abs(ret - (2 * g - g * g)) <= 8 * np.sqrt(r) + 1e-9
        )
        assert eta <= 4 * r + 1e-9
        gram = sum(np.outer(V.diagonal(), V.diagonal()) for V in shield) / (
            len(shield) * d
        )
        adj = X @ X.T == k - 1
        assert (
            -1e-8
            <= raw - (np.trace(gram) - (gram * adj).sum() / (k * (k + 1)))
            <= 2 * eta + 1e-8
        )


def arithmetic():
    for q in range(5, 40, 2):
        for h in range(1, q // 2 + 1):
            p = study.packing(q, h)
            b, M, B = p["labels"], p["modulus"], p["precision"]
            assert lcm(*range(1, B)) < b <= M == lcm(*range(1, B + 1)) < B * b
            assert 0.5 <= p["active"] <= 1 and 12 * study.previous.V <= p["m"] ** 2 + 1
            assert lcm(*range(1, q + 1)) % comb(q, h) == 0
            close(p["beta"], (M // b) * b / M / (p["m"] ** 2 + 1))
    for j in range(1, 15):
        c = study.certificate(j)
        a, p = c["a"], c["p"]
        assert (
            gcd(a, p) == 1
            and a % (1 << j) == 0
            and 0 < a - p < (1 << j)
            and p > (1 << j) * (1 + j) ** 4
        )
        assert all(p % i for i in range(2, isqrt(p) + 1))
        for z in range(2, 200):
            lam = Fraction(z, 200)
            if a * lam <= p:
                # At depth lambda the minimum allowed integral finite coordinate
                # is a multiple of lcm(1,...,ceil(1/lambda)-1).
                def required(v):
                    return lcm(
                        *range(1, (v.denominator + v.numerator - 1) // v.numerator)
                    )

                old = required(lam)
                new = required(lam * a / p)
                assert old % new == 0
                assert (a * old) % (1 << j) == 0
        close(
            study.certificate(j, err=1e-6)["zeta_bound"] - c["zeta_bound"],
            1e-6 * c["amplification"],
        )
    for n in [64, 65, 96, 127, 128, 1000, 5000]:
        m = n // 8
        assert n / m <= 9
        for a, b in product(range(2 * m + 1), repeat=2):
            if abs(a - b) < n / 32:
                u = max(0, max(a, b) - m)
                assert 0 <= u <= m and 0 <= a - u <= m and 0 <= b - u <= m


def blocks():
    for n in (6, 8, 10, 12, 14):
        for w in combinations(range(n), n // 2):
            x = "".join(str(int(i in w)) for i in range(n))
            rows = list(study.star(x))
            assert len(rows) == n // 2 and rows[-1][-1] == study.complement(x)
            assert sum(a * b for j, a, b, u in rows) == 1
            if (n // 2) % 3:
                assert list(study.live(x))[-1][2:] == (study.complement(x), 0)
    # Minimality of the four fixed pairs, independently of the general proof.
    pairs = list(combinations(range(8), 2))
    allx = [x for x in range(256) if x.bit_count() == 4]
    assert all(
        any(all(((x >> i) ^ (x >> j)) & 1 == 0 for i, j in es) for x in allx)
        for es in combinations(pairs, 3)
    )
    for c, t, x in product(range(4), range(2), range(2)):
        assert ((-1) ** t * ((-1) ** t * (c + t) + x)) % 4 == (c + (x ^ t)) % 4


def verify_gates():
    m, steps = study.circuit()
    assert m == 53 and "".join(str(i) for i, g in steps) == carrier.ROUTES[-1]
    for i, g in steps:
        assert sorted(g) == list(range(4 * m))
        assert all(
            j // (2 * m) + j % 2 == x // (2 * m) + x % 2 for j, x in enumerate(g)
        )
    for x in range(256):
        w = f"{x:08b}"
        _, _, out, c, b, sign = list(study.previous.replay(w, m, steps))[-1]
        assert c == b == 0 and int(out, 2) == (255 - x if x.bit_count() == 4 else x)
        if abs(x.bit_count() - 4) <= 1:
            assert sign == (-1 if x.bit_count() == 4 else 1)
    assert carrier.witness(carrier.ROUTES[-1]) == (2, 10, -1, [15, 112, 120])
    assert carrier.witness(carrier.ROUTES[-1], True) == (3, 13, 0, [3, 7, 15])
    for name in ("costs", "packing", "arrows", "histories"):
        with Path(__file__).with_name(name + ".csv").open() as f:
            rows = list(csv.DictReader(f))
        if name == "arrows":
            assert len(rows) == 32
            for j, row in enumerate(rows, 1):
                a, p = int(row["a"]), int(row["p"])
                assert a == (p // (1 << j) + 1) * (1 << j) and gcd(a, p) == 1
                close(float(row["amplification"]), np.sqrt(2 * p))
        if name == "costs":
            for row in rows:
                q = int(row["q"])
                if row["env_bits_lower"]:
                    close(float(row["env_bits_lower"]), log(1 + comb(q, q // 2), 2))


def sample_route(x, y):
    """Fixed list with input-dependent settings on n=96.
    The first graph omits two disjoint edges, so at most two opposite
    mismatches survive. Use all 12 possible neighbors for the second graph.
    Immediate recursive calls have width 24 and use the sorting base case.
    """
    from itertools import chain

    def sort(row):
        row = list(row)
        gates = []
        for end in range(len(row) - 1, 0, -1):
            for i in range(end):
                flag = row[i] > row[i + 1]
                gates.append((i, i + 1, flag))
                if flag:
                    row[i], row[i + 1] = row[i + 1], row[i]
        return gates

    def sub(a, b):
        assert sum(a) == sum(b)
        return sort(a) + sort(b)[::-1]

    n = len(x)
    m = n // 8
    assert n == 96 and sum(x) == sum(y)
    x = list(x)
    y = list(y)
    first = []
    for i, j in combinations(range(n), 2):
        if (i, j) in ((24, 25), (26, 27)):
            continue
        take = x[i] != y[i] and x[j] != y[j] and x[i] != x[j]
        if take:
            x[i], x[j] = x[j], x[i]
        first.append((i, j, take))
    todo = [i for i in range(2 * m, n) if x[i] != y[i]]
    assert len(todo) <= n // 16
    a, b = (sum(z[: 2 * m]) for z in (x, y))
    common = max(0, max(a, b) - m)
    matching = dict(zip(todo, range(m)))

    def prepare(z):
        u = sum(z[: 2 * m]) - common
        target = [1] * common + [0] * (m - common) + [1] * u + [0] * (m - u)
        path = sub(z[: 2 * m], target)
        z[: 2 * m] = target
        for i, j in product(range(2 * m, n), range(m)):
            flag = matching.get(i) == j
            path.append((i, j, flag))
            if flag:
                z[i], z[j] = z[j], z[i]
        return path

    forward, backward = prepare(x), prepare(y)
    assert x[2 * m :] == y[2 * m :]
    return list(chain(first, forward, sub(x[: 2 * m], y[: 2 * m]), reversed(backward)))


def sparse_example():
    rng = np.random.default_rng(10)
    first = None
    for a in [0, 1, 2, 19, 48, 81, 95, 96]:
        x = rng.permutation([1] * a + [0] * (96 - a)).tolist()
        y = rng.permutation(x).tolist()
        if a == 1:
            x = [int(i == 24) for i in range(96)]
            y = [int(i == 25) for i in range(96)]
        program = sample_route(x, y)
        itinerary = [(i, j) for i, j, take in program]
        if first is None:
            first = itinerary
        assert first == itinerary
        charge = 0
        for i, j, take in program:
            for site in (i, j, i):
                if take:
                    x[site], charge = charge, x[site]
            assert charge == 0
        assert x == y


if __name__ == "__main__":
    for q in (3, 5, 7, 9):
        for l in range(q // 2):
            channels(q, l)
    arithmetic()
    blocks()
    verify_gates()
    sparse_example()
    print("Computation. Eight equal-weight pairs routed on the same 96-site itinerary.")
    print(
        "Computation. Spectral identities, weak phases, arithmetic packing and arrows passed."
    )
    print(
        "Computation. All 256 eight-site runs, support cliques and balanced controls through 14 sites passed."
    )
