"""Finite tests of BHI-13. Run with asserts enabled and NumPy installed."""

from itertools import combinations, permutations, product
from math import comb, cosh, exp, factorial, log, sqrt
from pathlib import Path
import random
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose
import margins
import prefix

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(1513)


def close(a, b):
    assert_allclose(a, b, atol=1e-9, rtol=1e-9)


def normal(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def probe_moments():
    """Direct small matrix checks of the tilted two-copy observable."""
    I, X, Y, Z = (
        np.eye(2),
        np.array([[0, 1], [1, 0]]),
        np.array([[0, -1j], [1j, 0]]),
        np.diag([1, -1]),
    )
    sigma = [X, Y, Z]
    for h in (1, 2, 3):
        for seed in range(9):
            W = rng.normal(size=(3, 3))
            if seed == 0:
                W = np.diag([1, 0, 0])
            U, s, V = np.linalg.svd(W)
            obs = sum(
                W[a, b] * np.kron(sigma[a], sigma[b])
                for a, b in product(range(3), repeat=2)
            )
            a, b = s[0], s[1] + s[2]
            t = 0.31
            vals, vecs = np.linalg.eigh(obs)
            tilt = (vecs * np.exp(t * vals)) @ vecs.conj().T
            terms = [
                np.kron(
                    sum(u * z for u, z in zip(row, sigma)),
                    sum(u * z for u, z in zip(col, sigma)),
                )
                for row, col in zip(U.T, V)
            ]
            coeff = np.array(
                [np.trace(mat @ tilt).real / 4 for mat in [np.eye(4)] + terms]
            )
            close(tilt, sum(c * z for c, z in zip(coeff, [np.eye(4)] + terms)))
            assert coeff[0] + max(abs(coeff[1:])) <= exp(t * a) * cosh(t * b) + 1e-10
            power = np.array([[1]])
            test = np.zeros((4**h, 4**h), complex)
            for j in range(h):
                power = np.kron(power, tilt)
                test += np.kron(np.eye(4**j), np.kron(obs, np.eye(4 ** (h - j - 1))))
            for rank in [1, 2, 2**h]:
                z = normal((2**h, rank)) @ normal((rank, 2**h))
                psi = (
                    (z / np.linalg.norm(z))
                    .reshape((2,) * (2 * h))
                    .transpose([k for i in range(h) for k in (i, i + h)])
                    .ravel()
                )
                assert (
                    np.vdot(psi, power @ psi).real
                    <= rank * (exp(t * a) * cosh(t * b)) ** h + 1e-9
                )
                assert (
                    np.vdot(psi, test @ psi).real / h
                    <= a + b * sqrt(2 * log(rank) / h) + 1e-9
                )
    # Reconstruct all conditional contractions for a three-site two-copy vector.
    n = 3
    directions = np.array(
        [[x, y, x * y] for x, y in product((-1, 1), repeat=2)]
    ) / sqrt(3)
    effects = [(I + sum(v * M for v, M in zip(d, sigma))) / 4 for d in directions]
    for a, b in product(range(3), repeat=2):
        close(
            sum(
                9
                * directions[i, a]
                * directions[j, b]
                * np.kron(effects[i], effects[j])
                for i, j in product(range(4), repeat=2)
            ),
            np.kron(sigma[a], sigma[b]),
        )
    for rank in (1, 2, 8):
        z = normal((2**n, rank)) @ normal((rank, 2**n))
        z /= np.linalg.norm(z)
        psi = z.reshape((2,) * 6).transpose([0, 3, 1, 4, 2, 5]).reshape(4, 4, 4)
        values = []
        for u, v, w in permutations(range(3)):
            y = psi.transpose(u, v, w).reshape(16, 4)
            z0 = z.reshape((2,) * 6)
            tr = list(range(6))
            tr[u], tr[v] = tr[v], tr[u]
            sa = np.vdot(z0, z0.transpose(tr)).real
            tr[u + 3], tr[v + 3] = tr[v + 3], tr[u + 3]
            both = np.vdot(z0, z0.transpose(tr)).real
            tr[u], tr[v] = tr[v], tr[u]
            sb = np.vdot(z0, z0.transpose(tr)).real
            zz = sum(
                np.vdot(y, np.kron(M, M) @ y).real
                for M in [np.kron(a, b) for a, b in product(sigma, repeat=2)]
            )
            close(zz, 1 + 4 * (both - (sa + sb) / 2))
            values.append(zz)
        assert np.mean(values) <= 1 + (80 + 4 * log(rank)) / (n // 2 + 1) + 1e-10


def subset_check(q, i):
    """Explicit harmonic restriction and random pure directions."""
    sets = [frozenset(s) for s in combinations(range(q), i)]
    inc = np.array(
        [
            [s.issubset(t) for t in sets]
            for s in map(frozenset, combinations(range(q), i - 1))
        ],
        float,
    )
    basis = np.linalg.svd(inc, full_matrices=True)[2][len(inc) :].T
    close(inc @ basis, 0)
    for _ in range(6):
        phi = normal((2, 2))
        phi /= np.linalg.norm(phi)
        mat = np.eye(2) + 0.7 * (phi @ phi.conj().T)
        kernel = np.array(
            [
                [
                    mat[1, 1] ** len(s & t)
                    * mat[0, 0] ** (q - len(s | t))
                    * abs(mat[0, 1]) ** len(s ^ t)
                    for t in sets
                ]
                for s in sets
            ]
        )
        close(
            kernel @ basis, np.linalg.det(mat) ** i * mat[0, 0] ** (q - 2 * i) * basis
        )
    if q > 5:
        return
    lookup = {s: j for j, s in enumerate(sets)}
    d = len(sets) ** 2

    def act(perm):
        ind = [lookup[frozenset(perm[x] for x in s)] for s in sets]
        mat = np.eye(len(sets))[ind]
        return np.kron(mat, mat)

    x = 1.3
    avg = np.zeros((d, d))
    H = np.eye(d)
    for l in range(q + 1):
        for sites in combinations(range(q), l):
            P = np.zeros_like(avg)
            for dest in permutations(sites):
                perm = list(range(q))
                for a, b in zip(sites, dest):
                    perm[a] = b
                P += act(perm)
                if l == 2 and sites != dest:
                    H -= act(perm) / comb(q, 2)
            avg += x**l * P / (factorial(l) * comb(l + 3, 3))
    close(H @ avg, avg @ H)
    eig, Q = np.linalg.eigh(H)
    for r in range(1, i + 1):
        j = i - r + 1
        low = Q[:, eig < j * (q + 1 - j) / comb(q, 2) - 1e-8]
        assert (
            np.linalg.eigvalsh(low.T @ avg @ low).min()
            >= (1 + x) ** (q - i + r) / comb(q + 3, 3) - 1e-9
        )


def swap_test(q):
    k = q // 2
    words = list(map(frozenset, combinations(range(q), k)))
    n = len(words)
    A = np.array([[len(x ^ y) == 2 for x in words] for y in words], float)
    L = np.eye(n) - A / (k * (k + 1))
    perms = [
        [
            words.index(s ^ {a, b}) if len(s & {a, b}) == 1 else i
            for i, s in enumerate(words)
        ]
        for a, b in combinations(range(q), 2)
    ]
    signs = np.array([[1 - 2 * (i in s) for s in words] for i in range(q)]) / sqrt(n)
    mask = np.prod(signs[:k] * sqrt(n), axis=0) / sqrt(n)
    for r in range(1, q + 1):
        for signal in [0, 1]:
            beta = 0.05
            row = margins.masks(q, r, beta, signal)
            G = beta / r * signs[:r].T @ signs[:r] + signal / (q + 1) * np.outer(
                mask, mask
            )
            G += (1 - beta - signal / (q + 1)) / n
            energy = np.trace(L @ G)
            close(q * energy, row["qe"])
            ratio = (
                np.mean(
                    [abs(np.linalg.eigvalsh(G - G[np.ix_(p, p)])).sum() for p in perms]
                )
                / 2
                / energy
            )
            assert 0.5 - ratio >= row["guaranteed_gap"] - 1e-9
            if not signal:
                close(0.5 - ratio, row["guaranteed_gap"])


def star_scan():
    cases = 0
    for L in range(1, 10):
        patterns = list(product((0, 1), repeat=L))
        scans = []
        for flags in patterns:
            first = next((i + 1 for i, f in enumerate(flags) if f), 0)
            mapping = [margins.selector(flags, i)[0] for i in range(L + 1)]
            assert mapping[0] == first and sorted(mapping) == list(range(L + 1))
            scans.append(np.eye(L + 1)[mapping])
            for work in patterns if L <= 5 else [flags, flags[::-1]]:
                for a, b in enumerate(mapping):
                    assert margins.selector(flags, a, work) == (b, work)
                    assert margins.selector(flags, b, work, True) == (a, work)
                    cases += 1
        A = np.array(scans)
        assert np.linalg.matrix_rank(A[:, 0, :]) == L + 1
        assert np.linalg.matrix_rank(A.reshape(len(A), -1)) == 1 + L * (L + 1) // 2
        # The naive conjugation tests equality of dirty flags with the actual pattern.
        bad = np.array(
            [
                [not any(x ^ y for x, y in zip(bits, work)) for work in patterns]
                for bits in patterns
            ]
        )
        assert np.array_equal(bad, np.eye(len(patterns)))
    print(cases, "address and flag cases passed with forward and reverse scans.")
    for j in range(1, 7):
        row = margins.scan(j)
        assert row["first_hit"] > row["first_prime_hit"] >= row["random_hit"]
        assert (
            row["L"]
            >= row["early_reads"]
            >= row["L"] * (1 - margins.menu(j)["conditional_hit"])
        )
        if j == 1:
            from fractions import Fraction

            band = [p for p in margins.primes(64) if p > 8]
            miss = Fraction(1)
            total = Fraction(0)
            for p in band:
                total += miss
                miss *= Fraction(p - 1, p)
            close(float(total), row["early_reads"])
            close(float(1 - miss), margins.menu(j)["conditional_hit"])


def serial(columns):
    """Perform complete prefixes successively, without the streaming algorithm."""
    cols = [list(c) for c in columns]
    lengths = list(map(len, cols))
    edges = prefix.flow(lengths, [c.count("1") for c in cols])
    times = []
    for i, j, t in edges:
        s = 0
        for k in range(min(lengths[i], lengths[j])):
            s += int(cols[i][k]) - int(cols[j][k])
            cols[i][k], cols[j][k] = cols[j][k], cols[i][k]
            if s == t:
                break
        assert s == t
        times.append(k + 1)
    return ["".join(c) for c in cols], edges, times


def routes():
    ref = None
    for a in range(1 << 16):
        word = f"{a:016b}"
        log = prefix.simulate(word, 3)
        if ref is None:
            ref = log.route
        assert log.route == ref and len(ref) == 352 and log.peak == 48
        if word.count("1") == 8:
            assert prefix.balance([word[:6], word[6:12], word[12:]]) == serial(
                [word[:6], word[6:12], word[12:]]
            )
    print(
        "All 65536 words, one 352-visit order. All 12870 balanced inputs checked against serial prefixes."
    )
    gen = random.Random(19)
    tested = 0
    for g in range(2, 8):
        for n in range(2 * g + 2, 106, 2):
            route = None
            for shift in [0, 1, -1, 0]:
                weight = n // 2 + shift
                word = "".join(gen.sample("1" * weight + "0" * (n - weight), n))
                log = prefix.simulate(word, g)
                if route is None:
                    route = log.route
                assert route == log.route
                if shift == 0:
                    cols = []
                    j = 0
                    for size in prefix.shape(n, g):
                        cols.append(word[j : j + size])
                        j += size
                    assert prefix.balance(cols) == serial(cols)
                tested += 1
    for d in range(1, 10):
        for n in list(range(2, 500, 2)) + [2**k + 2 for k in range(10, 100)]:
            g = prefix.fanout(n, d)
            assert 2 * g ** (d + 1) >= n and (g == 2 or 2 * (g - 1) ** (d + 1) < n)
            assert prefix.plan(n, d)["levels"] <= d
    print(tested, "extra replays and integer depth bounds passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Tests require assertions")
    probe_moments()
    for q in [5, 7, 9]:
        for i in range(1, min(3, q // 2) + 1):
            subset_check(q, i)
        swap_test(q)
    print(
        "Pauli moments, swap statistics, harmonic restrictions, symmetric averages and mask bounds passed."
    )
    star_scan()
    routes()
    for name in ["masks", "scan", "storage"]:
        cmd = (
            ["prefix.py", "--table"]
            if name == "storage"
            else ["margins.py", "--table", name]
        )
        assert (
            subprocess.check_output([sys.executable, "-B", *cmd], cwd=HERE)
            == (HERE / (name + ".csv")).read_bytes()
        )
    print("All three tables reproduced.")
