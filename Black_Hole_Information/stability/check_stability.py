"""Finite and high-precision checks for BHI-09. NumPy is the only extra dependency."""

import csv
import unittest
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, log, exp, fsum
from pathlib import Path
import numpy as np
import stability as s


def entropy(x):
    eig = np.linalg.eigvalsh(x)
    if eig.min() < -1e-10:
        raise ValueError("not positive")
    return -fsum(v * log(v) for v in eig if v > 1e-14)


def slice_data(q):
    k = q // 2
    words = list(map(frozenset, combinations(range(q), k)))
    dist = np.array([[len(x - y) for y in words] for x in words])
    return words, dist, (s.GAMMA**2) ** dist / len(words)


def moves(words, q):
    pos = {x: i for i, x in enumerate(words)}
    for a, b in combinations(range(q), 2):
        L = np.zeros((len(pos), len(pos)))
        for j, x in enumerate(words):
            if b in x and a not in x:
                L[pos[(x - {b}) | {a}], j] = 1
        yield L
        yield L.T


def decimal_tail(q, cut):
    """Direct incidence polynomials for all tail eigenvalues, no ladder recurrence."""
    k = q // 2
    with localcontext() as ctx:
        ctx.prec = 48
        from math import lcm

        L = 1
        V = D(0)
        for j in range(1, 81):
            L = lcm(L, j)
            V += 1 / D(L * j * (j + 1))
        lam = 1 / (24 * V**2) ** 2
        mass = D(1)
        tail = []
        for t in range(k - cut):
            i = k - t
            if t:
                mass *= D(i + 1) / (q - i)
            f = D(1)
            value = f
            for h in range(1, t + 1):
                f *= lam * (t + 1 - h) * (t + 2 - h) / (h * h)
                value += f
            b = value * (1 - lam) ** i
            rel = mass * (q + 1 - 2 * i) / (q + 1 - i)
            tail.append((b, rel))
        tt = sum(b * a for b, a in tail)
        rem = sum(a for b, a in tail)
        return [
            float(1 - rem),
            float(tt),
            float(sum(b * a * (b * rem / tt).ln() for b, a in tail)),
        ]


class Pointer(unittest.TestCase):
    def test_unit_sign(self):
        U = range(1, 8, 2)
        sign = lambda z: 1 - 2 * (z % 8 == 1)
        self.assertEqual(sum(map(sign, U)) / 4, 0.5)
        self.assertEqual(sum(sign(z) * sign(7 * z) for z in U), 0)
        self.assertAlmostEqual(
            s.pointer()["test_floor_at_zero"] ** 2, float((Q(3, 5) - Q(1, 2)) / 6) / s.V
        )
        self.assertAlmostEqual(
            s.pointer(20)["lip_floor"] - s.pointer(0)["lip_floor"], 40 * log(2)
        )

    def test_valuation_cancellation(self):
        for v in product(range(4), repeat=3):
            for change in product(range(-1, 2), repeat=3):
                if min(a + b for a, b in zip(v, change)) < 0:
                    continue
                for z in range(1, 8, 2):
                    old, new = z, z
                    for p, a, b in zip([3, 5, 11], v, change):
                        old = old * pow(p, -a, 8) % 8
                        new = new * pow(p, b, 8) * pow(p, -a - b, 8) % 8
                    self.assertEqual(old, new)

    def test_finite_cover(self):
        for j in range(1, 6):
            ps = s.primes(2 * (1 << j) + 1, 233)
            self.assertEqual(s.cover(j, 233, 6)[0], sum((p << 6) // 2**j for p in ps))
            for p in ps:
                for k in range(1, 65):
                    lam = Q(k, 64)
                    r = s.arrow(p, j, lam)
                    self.assertTrue(Q(1, 2) < lam * r <= 1)
                    self.assertEqual((p * r) % 2**j, 0)
                    self.assertLessEqual(p * r, 64 * p)

    def test_parity_fraction(self):
        for q in [3, 5, 7, 9, 11]:
            k = q // 2
            L = sum((i < k) != (j < k) for i in range(q) for j in range(q))
            self.assertEqual(L, 2 * k * (k + 1))


class Entropy(unittest.TestCase):
    def test_spectral_formula(self):
        for q in [3, 5, 7, 9, 11, 31, 63, 127]:
            k = q // 2
            for i, (r, b) in enumerate(s.spectral(q)):
                v = (1 - s.GAMMA**2) ** i * sum(
                    comb(k - i, j) * comb(k + 1 - i, j) * (s.GAMMA**2) ** j
                    for j in range(k - i + 1)
                )
                self.assertAlmostEqual(exp(b), v, delta=1e-12 * max(1, v))
                self.assertAlmostEqual(
                    exp(r), (comb(q, i) - (comb(q, i - 1) if i else 0)) / comb(q, k), 12
                )

    def test_clipped_coefficients(self):
        for q in (5, 7, 9):
            words, dist, rho = slice_data(q)
            d = len(words)
            eig, vec = np.linalg.eigh(rho)
            for cap in (0.87, 1.01, 1.2):
                B = (vec * np.minimum(eig, cap / d)) @ vec.T
                m, u = s.clipped(q, log(cap))
                self.assertAlmostEqual(np.trace(B), m, 12)
                self.assertAlmostEqual(d * B[dist == 1].mean() / m, u, 12)

    def test_clipping_and_schur(self):
        rng = np.random.default_rng(709)
        for q in (5, 7):
            words, dist, rho = slice_data(q)
            d = len(words)
            O = np.linalg.qr(rng.normal(size=(d, d)))[0]
            for e in (0.01, 0.4, 0.9):

                def channel(x):
                    return (1 - e) * x + e * O @ x @ O.T

                err = e * (1 - np.mean(O.diagonal() ** 2))
                corr = (1 - e) + e * np.outer(O.diagonal(), O.diagonal())
                np.fill_diagonal(corr, 1)
                full = entropy(channel(rho)) - entropy(rho)
                eig, vec = np.linalg.eigh(rho)
                for cap in (0.8, 1.0, 1.05, 2.0):
                    x = (vec * np.minimum(eig, cap / d)) @ vec.T
                    mass = np.trace(x)
                    x /= mass
                    self.assertLessEqual(
                        mass * (entropy(channel(x)) - entropy(x)), full + 1e-11
                    )
                    tv = np.linalg.norm(channel(x) - x * corr, ord="nuc") / 2
                    self.assertLessEqual(tv, (2 * err * cap / mass) ** 0.5 + 1e-10)
                total = sum(
                    np.sum(L * (channel(L) - corr * L)) for L in moves(words, q)
                )
                self.assertLessEqual(
                    abs(total) / (d * (q // 2) * (q // 2 + 1)), err + 1e-11
                )

    def test_triple_bound_after_clipping(self):
        for q in (5, 7, 9):
            words, dist, rho = slice_data(q)
            d = len(words)
            k = q // 2
            a = k * (k + 1)
            eig, vec = np.linalg.eigh(rho)
            for cap in (1, 1.1, 2):
                x = (vec * np.minimum(eig, cap / d)) @ vec.T
                x /= np.trace(x)
                u = d * x[dist == 1].mean()

                def J(t):
                    return ((1 + 2 * t) * log(1 + 2 * t) + 2 * (1 - t) * log(1 - t)) / 3

                for c in (0.0, 0.25, 0.7):
                    lower = (
                        (q // 3) * 2 * a / (q * (q - 1)) * (J(u) - J(-u / 2)) * (1 - c)
                    )
                    self.assertGreaterEqual(
                        entropy(x * c**dist) - entropy(x), lower - 1e-11
                    )

    def test_hiding_dense(self):
        for q in (5, 7, 9):
            words, dist, rho = slice_data(q)
            d = len(words)
            k = q // 2
            _, U = np.linalg.eigh((dist == 1).astype(float))
            for cut in range(k):
                w = U[:, -comb(q, cut) :]
                P = w @ w.T
                R = np.eye(d) - P
                m = s.hiding(q, cut)
                r = m["rank_fraction"]

                def channel(x):
                    return P @ x @ P + (R * np.diag(R @ x @ R)) @ R / (1 - r)

                self.assertLess(np.linalg.norm(channel(np.eye(d)) - np.eye(d)), 1e-11)
                self.assertAlmostEqual(
                    entropy(channel(rho)) - entropy(rho), m["loss_nats"], 11
                )
                success = np.diag(P) ** 2 + (R**4).sum(axis=1) / (1 - r)
                self.assertLessEqual(1 - success.min(), m["word_error_ceiling"] + 1e-10)
                signals = [
                    (np.sum(L * channel(L)), np.sum(channel(L) ** 2))
                    for L in moves(words, q)
                ]
                raw, returned = 1 - np.sum(signals, axis=0) / (d * k * (k + 1))
                self.assertGreaterEqual(raw, m["arrow_deficit_floor"] - 1e-11)
                self.assertGreaterEqual(returned, raw - 1e-11)

    def test_large_direct_sum(self):
        for q in [2047, 4095, 8191, 16383]:
            v = s.hiding(q)
            answer = decimal_tail(q, v["cut"])
            for key, exact in zip(("rank_fraction", "probe_tail", "loss_nats"), answer):
                self.assertAlmostEqual(v[key], exact, delta=1e-8 * abs(exact))

    def test_rate(self):
        self.assertAlmostEqual(s.RATE, 0.006606025704659, 14)
        for q in [63, 1023, 8191, 16383]:
            t = s.spectral(q)
            self.assertAlmostEqual(fsum(exp(a + b) for a, b in t), 1, 8)
            self.assertTrue(
                all(
                    b <= q * s.RATE - s.SPEED * (i - q * s.PEAK) + 1e-9
                    for i, (_, b) in enumerate(t)
                )
            )


class Controllers(unittest.TestCase):
    def test_permutations(self):
        for (n, m), program in s.circuits().items():
            self.assertEqual(len(program), {4: 9, 6: 15}[n])
            for i, g in program:
                self.assertIn(i, range(n))
                self.assertEqual(sorted(g), list(range(4 * m)))
                for x, y in enumerate(g):
                    self.assertEqual(x // (2 * m) + x % 2, y // (2 * m) + y % 2)

    def test_explicit_actions(self):
        for (n, m), steps in s.circuits().items():
            outside = 0
            for bits in product("01", repeat=n):
                word = "".join(bits)
                w = word.count("1")
                for _, _, data, c, b, phase in s.replay(word, m, steps):
                    self.assertEqual(data.count("1") + c, w)
                target = "".join("10"[int(i)] for i in word) if 2 * w == n else word
                if abs(w - n // 2) <= 1:
                    self.assertEqual(phase, -1 if 2 * w == n else 1)
                if m == 8 and abs(w - n // 2) > 1:
                    self.assertNotEqual((data, c, b), (target, 0, 0))
                    outside += 1
                else:
                    self.assertEqual((data, c, b), (target, 0, 0))
            self.assertEqual(outside, 14 if m == 8 else 0)

    def test_composition(self):
        for n in [6, 8, 10, 12]:
            for subset in combinations(range(n), n // 2):
                x = tuple(int(i in subset) for i in range(n))
                y = tuple(1 - i for i in x)
                self.assertEqual(s.matching(x), y if n // 2 % 2 else x)
                for a, b in combinations(range(n), 2):
                    self.assertEqual(s.omit_pair(x, a, b), y if x[a] != x[b] else x)

    def test_matching_from_actual_four_site_calls(self):
        g = s.circuits()[4, 3]
        for bits in product("01", repeat=6):
            if abs(bits.count("1") - 3) > 1:
                continue
            data = list(bits)
            if bits.count("1") == 3:
                for i in range(0, 6, 2):
                    ids = [j for j in range(6) if j not in (i, i + 1)]
                    _, _, word, c, b, _ = list(
                        s.replay("".join(data[j] for j in ids), 3, g)
                    )[-1]
                    self.assertEqual((c, b), (0, 0))
                    for j, v in zip(ids, word):
                        data[j] = v
                    data[i], data[i + 1] = data[i + 1], data[i]
            self.assertEqual(
                tuple(data),
                tuple("10"[int(v)] for v in bits) if bits.count("1") == 3 else bits,
            )

    def test_tables(self):
        for name, gen in [("bounds", s.table), ("histories", s.histories)]:
            with Path(__file__).with_name(name + ".csv").open() as f:
                self.assertEqual(
                    list(csv.reader(f)), [list(map(str, row)) for row in gen()]
                )


if __name__ == "__main__":
    unittest.main()
