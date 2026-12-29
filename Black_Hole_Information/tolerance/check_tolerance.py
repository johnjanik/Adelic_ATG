"""BHI-12 finite identities, arithmetic examples, and clean-control checks."""

import csv
import itertools as it
import math
from pathlib import Path
import random
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose

import blocks
import tolerance as study

HERE = Path(__file__).resolve().parent


def close(x, y):
    assert_allclose(x, y, atol=1e-10, rtol=1e-9)


def entropy(p):
    v = p[p > 0]
    return -(v * np.log(v)).sum()


def tetrahedron():
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    frame = []
    dual = []
    for x, y in it.product((-1, 1), repeat=2):
        t = np.einsum("i,ijk->jk", np.array([x, y, x * y]) / math.sqrt(3), pauli)
        M = (np.eye(2) + t) / 4
        v = np.linalg.eigh(M)[1][:, 1].conj() / math.sqrt(2)
        close(np.outer(v.conj(), v), M)
        frame.append(v)
        dual.append((np.eye(2) + 3 * t) / 2)
    for i, j in it.product(range(4), repeat=2):
        close(np.trace(dual[i] @ dual[j]), 5 if i == j else -1)
    return np.array(frame)


def information_check():
    rng = np.random.default_rng(135)
    local = tetrahedron()
    for q in (2, 3):
        frame = local
        for _ in range(q - 1):
            frame = np.kron(frame, local)
        dim = 2**q
        digits = np.array(list(it.product(range(4), repeat=q)))
        for R in (1, 2, dim, 0):
            state = (
                np.eye(dim)
                if R == 0
                else (rng.normal(size=(dim, R)) + 1j * rng.normal(size=(dim, R)))
                @ (rng.normal(size=(R, dim)) + 1j * rng.normal(size=(R, dim)))
            )
            state = state / np.linalg.norm(state)
            rank = R or dim
            prob = np.abs(frame @ state @ frame.T) ** 2
            close(prob.sum(), 1)
            info = entropy(prob.sum(0)) + entropy(prob.sum(1)) - entropy(prob)
            assert info <= math.log(rank) + 1e-10
            if rank == 1:
                close(info, 0)
            law = prob.reshape((4,) * (2 * q))

            def H(indices):
                return entropy(
                    law.sum(axis=tuple(i for i in range(2 * q) if i not in indices))
                )

            costs = []
            for order in it.permutations(range(q)):
                past = []
                for j in range(q - 1):
                    i, k = order[j : j + 2]
                    obs = [i, k, i + q, k + q]
                    costs.append(
                        sum(H(past + [x]) for x in obs) - 3 * H(past) - H(past + obs)
                    )
                    past += [i, i + q]
            assert np.mean(costs) <= (math.log(16) + 2 * info) / (q - 1) + 1e-9
            gaps = []
            for i, j in it.combinations(range(q), 2):
                score = 6 * (digits[:, i] == digits[:, j]).astype(float) - 1
                test = np.sum(prob * score[:, None] * (score[None, :] - 1))
                perm = list(range(q))
                perm[i], perm[j] = perm[j], perm[i]
                idx = np.arange(dim).reshape((2,) * q).transpose(perm).reshape(-1)
                gap = np.vdot(state, state[np.ix_(idx, idx)] - state[idx, :])
                close(test, gap)
                gaps.append(gap.real)
            assert np.mean(gaps) <= 15 * math.sqrt(2 * max(0, np.mean(costs))) + 1e-9
            if R == 0:
                close(gaps, 0.5)
    print(
        "Tetrahedral reconstruction, swap differences and conditional information passed."
    )


def spectrum_check(q):
    k = q // 2
    words = [frozenset(c) for c in it.combinations(range(q), k)]
    d = len(words)
    L = np.eye(d) - np.array([[len(x ^ y) == 2 for x in words] for y in words]) / (
        k * (k + 1)
    )
    vals, basis = np.linalg.eigh(L)
    perms = []
    for i, j in it.combinations(range(q), 2):
        perms.append(
            [
                words.index(x ^ {i, j}) if len(x & {i, j}) == 1 else k
                for k, x in enumerate(words)
            ]
        )
    close(
        np.eye(d) - sum(np.eye(d)[p] for p in perms) / len(perms), L * (q + 1) / (2 * q)
    )
    for margin in (0, 0.125, 0.25, 0.375, 0.5):
        row = study.swaps(q, margin)
        sets = [frozenset(a) for a in it.combinations(range(q), row["h"])]
        Z = np.array([[(-1) ** len(x & s) for s in sets] for x in words])
        first = np.array([(-1) ** len(x & words[0]) for x in words])
        u, v = row["beta_mask"], row["beta_symmetric"]
        G = (
            (1 - u - v) * np.ones((d, d))
            + u * np.outer(first, first)
            + v * Z @ Z.T / len(sets)
        ) / d
        e = np.trace(L @ G)
        close(e, 1 / q)
        errors = [
            np.abs(np.linalg.eigvalsh(G - G[np.ix_(p, p)])).sum() / 2 for p in perms
        ]
        close(np.mean(errors) / e, row["swap_ratio"])
        close(q * (1 - np.mean((G[L < 0] * d) ** 2)), row["scaled_return"])
    if q > 7:
        return
    for i in range(1, k + 1):
        Q = basis[:, np.isclose(vals, i * (q + 1 - i) / (k * (k + 1)))]
        m = Q.shape[1]
        assert m == math.comb(q, i) - math.comb(q, i - 1)
        W = [Q.T @ Q[p] for p in perms]
        ev, V = np.linalg.eigh(np.eye(m * m) - sum(np.kron(u, u) for u in W) / len(W))
        for t in range(1, i + 1):
            low = V[:, ev < t * (q + 1 - t) / len(W) - 1e-8]
            D = low.shape[1]
            assert D <= (i + 1) * sum(4**j * math.comb(q, j) for j in range(t))
            close(
                np.trace((low @ low.T).reshape(m, m, m, m), axis1=1, axis2=3),
                np.eye(m) * D / m,
            )
            if t == 1:
                assert D == 1


def menu_check():
    band = [11, 13, 17, 19]
    hit = mean = second = 0.0
    for flags in it.product([0, 1], repeat=len(band)):
        mass = math.prod((1 / p if yes else 1 - 1 / p) for p, yes in zip(band, flags))
        count = sum(flags)
        hit += mass * bool(count)
        mean += mass * count
        second += mass * count**2
        selected = [
            (j == flags.index(1)) if count else False for j in range(len(flags))
        ]
        assert sum(selected) == bool(count)
    close(hit, 1 - math.prod(1 - 1 / p for p in band))
    close(mean, sum(1 / p for p in band))
    close(second, mean + mean**2 - sum(1 / p**2 for p in band))
    for j in range(1, 7):
        r = study.menu(j)
        P = r["P"]
        for p in [a for a in study.primes(P * P) if a > P]:
            a = (1 << j) * (p // (1 << j) + 1)
            assert p < a < 2 * p and math.gcd(p, a) == 1 and a * (P - 2**j) <= p * P
        assert r["one"] < r["union"] < r["strip"]
        close(r["column_norm"] ** 2, r["labels"])
        close(r["union"], r["strip"] * r["conditional_hit"])
    assert study.sampling(4, epsilon=0.1)["trials"] is None
    print(
        "Finite prime domains, unnormalized column norm, selector and second moments passed."
    )


def codes_check():
    for n in range(1, 11):
        progress = [0] * (n + 1)
        for x in range(1 << n):
            word = f"{x:0{n}b}"
            w = word.count("1")
            assert blocks.rank_word(word) == progress[w]
            assert blocks.unrank(n, w, progress[w]) == word
            progress[w] += 1
    count = 0
    for g in range(2, 6):
        for h in range(g):
            sizes = [2 * g, 4 * g]
            n = sum(sizes) + 2 * h
            for w, v in it.product(range(2 * g + 1), range(4 * g + 1)):
                a = n // 2 - w - v
                if not 0 <= a <= 2 * h:
                    continue
                weights = [w, v] + ([a] if h else [])
                rows = blocks.split(sizes, h, weights, g)
                assert [sum(row.targets) for row in rows] == weights
                for j in range(g):
                    assert 2 * sum(
                        r.targets[j] for r in rows if j < len(r.targets)
                    ) == 6 + 2 * (j < h)
                for row in rows[:2]:
                    D = math.comb(row.size, sum(row.targets))
                    assert D <= math.prod(row.radix) * (1 + row.width) ** g
                count += 1
    print(count, "full and short-row quota systems passed.")


def routes_check():
    fixed = None
    for i in range(65536):
        word = f"{i:016b}"
        result = blocks.simulate(word)
        if fixed is None:
            fixed = result.route
        assert result.route == fixed and result.peak == 33
    assert len(fixed) == 664
    choices = random.Random(221)
    tested = 0
    for g, b in ((2, 8), (3, 12), (4, 16)):
        for n in range(b + 2, 74, 2):
            order = None
            for j in (0, -1, 0, 1):
                x = n // 2 + j
                word = "".join(choices.sample("1" * x + "0" * (n - x), n))
                result = blocks.simulate(word, g, b)
                if order is None:
                    order = result.route
                assert result.route == order
                tested += 1
    for d in range(1, 7):
        for n in list(range(2, 500, 2)) + [2**j + 2 for j in range(10, 64)]:
            assert blocks.plan(n, d)["levels"] <= d
    print(
        "All 65536 inputs on a fixed 664-visit list and",
        tested,
        "further replays passed.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for q in (5, 7, 9):
        spectrum_check(q)
    print(
        "Single and simultaneous spectra, full mask mixtures, ranks and partial traces passed."
    )
    information_check()
    menu_check()
    codes_check()
    routes_check()
    for name in ("menus", "swaps", "memory"):
        cmd = (
            ["blocks.py", "--table"]
            if name == "memory"
            else ["tolerance.py", "--table", name]
        )
        assert (
            subprocess.check_output([sys.executable, "-B", *cmd], cwd=HERE)
            == (HERE / (name + ".csv")).read_bytes()
        )
    print("All three tables reproduced.")
