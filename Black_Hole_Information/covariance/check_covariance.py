"""BHI-11 finite checks. Run without -O. The exhaustive C++ run is separate."""

from fractions import Fraction
from itertools import combinations, permutations
from math import comb, gcd
from pathlib import Path
import csv
import subprocess
import sys
import numpy as np
from numpy.testing import assert_allclose

import certify
import covariance as study
import joint
import resources as earlier

HERE = Path(__file__).resolve().parent


def close(a, b):
    assert_allclose(a, b, rtol=1e-9, atol=1e-10)


def make_slice(q):
    k = q // 2
    words = [sum(1 << j for j in c) for c in combinations(range(q), k)]
    d = len(words)
    index = {x: i for i, x in enumerate(words)}
    adjacency = np.array([[(x ^ y).bit_count() == 2 for x in words] for y in words])
    L = np.eye(d) - adjacency / (k * (k + 1))
    signs = np.array(
        [[(-1) ** (x & y).bit_count() for x in words] for y in words]
    ) / np.sqrt(d)
    vals, basis = np.linalg.eigh(L)
    root = (basis * np.sqrt(vals.clip(min=0) * (vals > 1e-10))) @ basis.T
    return words, index, signs, L, root


def half_trace(A):
    return np.abs(np.linalg.eigvalsh(A)).sum() / 2


def mask_test(q):
    words, index, Z, L, root = make_slice(q)
    d = len(words)
    result = study.mask(q)
    levels = list(study.spectrum(q))
    assert sum(m * w for m, nu, w in levels) == 1
    assert sum(m * w * nu for m, nu, w in levels) == Fraction(q + 1, q)
    F = Z @ Z.T / d
    close(
        np.linalg.eigvalsh(F), sorted(float(w) for m, nu, w in levels for _ in range(m))
    )
    A = np.outer(Z[0], Z[0])
    G = (1 - 1 / q) * np.ones_like(A) / d + A / q
    diff = (A - F) / q
    Kdiff = root @ diff @ root
    close(half_trace(diff), result["trace_G"])
    close(half_trace(Kdiff), result["trace_K"])
    close(np.trace(L @ G), result["energy"])
    close(np.trace(diff @ L), 0)
    # Compute the actual multipliers on edges, then square for trace return.
    e = np.where(L < 0)
    close(q * (1 - np.mean((d * G[e]) ** 2)), result["scaled_return"])
    all_swaps = []
    line = []
    for i, j in combinations(range(q), 2):
        both = (1 << i) | (1 << j)
        perm = [
            index[w ^ both] if (w & both).bit_count() == 1 else index[w] for w in words
        ]
        err = half_trace(G - G[np.ix_(perm, perm)])
        all_swaps.append(err)
        if j == i + 1:
            line.append(err)
    close(np.mean(all_swaps) / result["energy"], result["swap_over_e"])
    close(q * q * np.mean(line), result["scaled_line"])
    # Simultaneous transpositions on matrix units. Check the low spectral rank and
    # orthogonality estimate directly at q=5, independently of the mask calculation.
    if q == 5:
        vals, basis = np.linalg.eigh(L)
        for i, (m, nu, w) in enumerate(levels):
            if i == 0:
                continue
            Q = basis[:, np.isclose(vals, float(nu))]
            avg = np.zeros((m * m, m * m))
            for a, b in combinations(range(q), 2):
                h = (1 << a) | (1 << b)
                perm = [
                    index[x ^ h] if (x & h).bit_count() == 1 else index[x]
                    for x in words
                ]
                U = Q.T @ Q[perm]
                avg += np.kron(U, U) / comb(q, 2)
            eig, V = np.linalg.eigh(np.eye(m * m) - avg)
            low = V[:, eig < i / (128 * q)]
            assert low.shape[1] == 1
            close(
                np.trace((low @ low.T).reshape(m, m, m, m), axis1=1, axis2=3),
                np.eye(m) / m,
            )


def channel_test():
    rng = np.random.default_rng(117)
    q = 5
    words, index, Z, L, root = make_slice(q)
    d = len(words)
    k = q // 2
    U = [
        np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]
        for _ in range(3)
    ]
    v = np.array([a.diagonal() / np.sqrt(d) for a in U])
    G = v.T @ v.conj() / len(v)
    eta = 1 - np.trace(G).real
    e = np.trace(L @ G).real
    delta = ret = 1.0
    for i, j in permutations(range(q), 2):
        l = np.zeros((d, d))
        for col, x in enumerate(words):
            if (x >> i) & 1 and not (x >> j) & 1:
                l[index[x ^ (1 << i) ^ (1 << j)], col] = 1
        T = sum(u @ l @ u.T.conj() for u in U) / len(U)
        delta -= np.vdot(l, T).real / (d * k * (k + 1))
        ret -= np.vdot(T, T).real / (d * k * (k + 1))
    assert 0 < eta < 1 and e <= delta <= e + 2 * eta and 0 <= ret <= 2 * delta
    # Compare K to the twirl, calculated directly from all permutations.
    avg = np.zeros_like(G)
    err = 0
    for order in permutations(range(q)):
        ix = [index[sum(1 << order[j] for j in range(q) if x >> j & 1)] for x in words]
        H = G[np.ix_(ix, ix)]
        avg += H / 120
        if sum(j != i for i, j in enumerate(order)) == 2:
            err += half_trace(H - G) / 10
    close(np.trace(L @ (G - avg)), 0)
    close(L @ avg, avg @ L)
    assert half_trace(root @ (G - avg) @ root) <= 1.34 * half_trace(G - avg)
    # Pinching and the square-root Dirichlet energy in the proof of the swap test.
    vals, Q = np.linalg.eigh(L)
    rhs = 0.0
    for nu in (0, 5 / 6, 4 / 3):
        B = Q[:, np.isclose(vals, nu)]
        a, V = np.linalg.eigh(B.T @ G @ B)
        A = (B @ V * np.sqrt(a.clip(min=0))) @ (B @ V).T.conj()
        for i, j in combinations(range(q), 2):
            h = (1 << i) | (1 << j)
            perm = [
                index[x ^ h] if (x & h).bit_count() == 1 else index[x] for x in words
            ]
            rhs += np.linalg.norm(A - A[np.ix_(perm, perm)]) ** 2 / 20
    assert 0 < rhs <= err + 1e-10


def arrow_test():
    count = 0
    for B in (16, 23, 32, 64):
        assert study.cutoff(B)["plateau_fraction_lower"] >= 2 / 3
        # All the way to 2B, including powers with sizes above the prime cutoff.
        good = [
            a for a in range(1, 2 * B + 1) if study.angular(B, Fraction(1), a)[0] == a
        ]
        for a in good:
            for b in good:
                if gcd(a, b) != 1 or max(a, b) >= 2 * min(a, b):
                    continue
                for t in (1, 2, 3, 7, 67, 71, 67 * 71):
                    initial, final = study.transport(
                        B, Fraction(b, max(a, b)), t * b, a, b
                    )
                    assert final[0] * b == a * initial[0] and initial[1:] == final[1:]
                    count += 1
    start, end = study.transport(32, Fraction(9, 16), 33, 5, 3)
    assert start == (33, Fraction(3, 176), 1) and end == (55, Fraction(3, 176), 1)
    # Same size bound on the arrow is sufficient, but a new prime can break invariance.
    start, end = study.transport(16, Fraction(9, 16), 11, 17, 11)
    assert start[1:] != end[1:]
    print(count, "exact smooth transports and one new-prime control passed.")


def controller_test():
    m, steps = earlier.circuit()
    assert m == 53 and "".join(str(i) for i, _ in steps) == joint.ORDER
    for _, g in steps:
        assert sorted(g) == list(range(4 * m))
        assert all(
            (j // (2 * m) + j % 2) == (v // (2 * m) + v % 2) for j, v in enumerate(g)
        )
    for w in range(256):
        word = f"{w:08b}"
        _, _, out, c, b, sign = list(earlier.previous.replay(word, m, steps))[-1]
        assert (c, b) == (0, 0) and int(out, 2) == (
            255 - w if w.bit_count() == 4 else w
        )
        if 3 <= w.bit_count() <= 5:
            assert sign == (-1 if w.bit_count() == 4 else 1)
    for full, bound, count in [(False, 2, 30174), (True, 3, 65468)]:
        for width in (1, 2):
            result, n = joint.witness(full, width)
            assert (result[0], n) == (bound, count)
    num = 0
    for k in range(2, 9):
        for edges in permutations(study.AB + study.BC, k):
            if not any(i < 2 for i, j in edges) or not any(i >= 2 for i, j in edges):
                continue
            x, y, z = study.collision(edges)
            assert x != y and x.count("1") == y.count("1") == z.count("1")
            assert (
                study.greedy(x, study.PAIRS + edges)
                == study.greedy(y, study.PAIRS + edges)
                == z
            )
            num += 1
    assert num == 109472
    print("Gate table, 256 inputs, joint supports and", num, "ordered paths passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    for q in [5, 7, 9]:
        mask_test(q)
    channel_test()
    print("Full Gram matrices, energy, swap tests and channel estimates passed.")
    for key in ("masks", "cutoffs"):
        text = subprocess.check_output(
            [sys.executable, "-B", str(HERE / "covariance.py"), "--table", key]
        )
        assert text == (HERE / (key + ".csv")).read_bytes()
    arrow_test()
    controller_test()
    with (HERE / "orders.csv").open() as f:
        orders = list(csv.DictReader(f))
        assert [
            sum(int(row[j]) for row in orders)
            for j in ["joined", "ends", "filled", "local", "flow"]
        ] == [50498928, 10205650, 74870556, 2889276, 3125]
    certify.verify()
    assert (
        certify.margin(certify.equations("012341567253571642130"), certify.bank()[0])
        == 1
    )
