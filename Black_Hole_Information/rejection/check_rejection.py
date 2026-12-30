"""Exact finite cuts and modular tests for the rejected-sector study."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log2, sqrt

import numpy as np
from scipy.linalg import expm
from sympy import Matrix, SparseMatrix

if not __debug__:
    raise SystemExit("Run without -O. The checks need assertions.")

errors = {}


def check(label, a, b, tol=3e-12):
    err = float(np.max(np.abs(np.asarray(a)-b)))
    assert err < tol, (label, err)
    errors[label] = max(errors.get(label, 0.), err)


def save(name, fields, rows):
    with open(name, "w", newline="", encoding="utf8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x
                             for x in row])


binary = ["".join(s) for s in product("01", repeat=4)]
codes = {"C": ["0011", "0101", "1001", "1100"],
         "T": ["0011", "0110", "1001", "1100"]}


def weight(w):
    return w.count("1")


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def failure_links(code, width):
    rejected = sorted(set(binary)-set(code))
    cells, edges = [], set()
    for S in combinations(range(4), width):
        for value in product("01", repeat=width):
            cell = {w for w in binary if all(w[i] == v for i, v in zip(S, value))}
            if cell.isdisjoint(code):
                cells.append(cell)
                edges.update((x, y) for x, y in combinations(sorted(cell), 2)
                             if hamming(x, y) == 1)
    dist = np.full((12, 12), 100)
    np.fill_diagonal(dist, 0)
    for x, y in edges:
        i, j = rejected.index(x), rejected.index(y)
        dist[i, j] = dist[j, i] = 1
    for k in range(len(dist)):
        dist = np.minimum(dist, dist[:, k, None]+dist[None, k, :])
    sizes = Counter(tuple(np.where(row < 100)[0]) for row in dist)
    assert all(len(g) == n for g, n in sizes.items())
    return rejected, cells, edges, sorted(sizes.values()), int(dist[dist < 100].max())


def cube_tests():
    rows = []
    for name, code in codes.items():
        for k in [1, 2, 3]:
            r, cells, edges, sizes, diam = failure_links(code, k)
            uncovered = set(r)-set().union(*cells)
            expected = [1]*12 if k == 1 else ([1, 1, 10] if k == 2 and name == "C" else [12])
            assert sizes == expected
            if k == 2 and name == "C":
                assert uncovered == {"0001", "1101"}
            rows.append([name, k, len(cells), len(edges), "|".join(map(str, sizes)),
                         diam, "|".join(sorted(uncovered)) or "-"])
        eqs = []
        for w, x, y, z in product(r, repeat=4):
            if weight(w)+weight(x) != weight(y)+weight(z):
                continue
            eqs.append([int(w == v)+int(x == v)-int(y == v)-int(z == v) for v in r])
        # The nullspace of the replicated stationary constraints is span{1,N}.
        mat = Matrix(sorted(set(tuple(row) for row in eqs)))
        assert mat.rank() == 10 and not any(mat*Matrix(list(map(weight, r))))
        for degree in (2, 3):
            terms = [s for j in range(degree+1) for s in combinations(range(4), j)]
            design = [[int(all(w[i] == "1" for i in s)) for s in terms]
                      for w in binary if w not in ("0001", "1101")]
            assert len(terms)-Matrix(design).rank() == degree-2
    save("failures.csv", "clock width cells edges component_sizes max_finite_distance uncovered", rows)


def cut_rank(terms, left):
    rows, cols, entries = {}, {}, {}
    for key, value in terms.items():
        if value:
            rk = tuple(key[i] for i in left)
            ck = tuple(t for i, t in enumerate(key) if i not in left)
            coord = (rows.setdefault(rk, len(rows)), cols.setdefault(ck, len(cols)))
            entries[coord] = value
    return int(SparseMatrix(len(rows), len(cols), entries).rank())


def unit(dst, src):
    return tuple(i+j for i, j in zip(dst, src))


def coeffs(u, v, sign=lambda m: 1, pulse_phase=False, activate=True):
    # Label matrix units and each remainder are independent. For the pulse
    # sign split each balancing remainder into low (l) and high (h) parts.
    out = defaultdict(F)
    for w in product("01r", "01r", *([("01lh" if pulse_phase else "01r")]*2)):
        z = sign(tuple(int(x not in "01") for x in w))
        if pulse_phase and w[2] in "1l" and w[3] in "0h":
            z *= -1
        out[unit(w, w)+("I",)] += z
    if not activate:
        return out
    states = [{"0011": 1}, {"0101": u[0], "0110": u[1]},
              {"1001": v[0], "1010": v[1]}, {"1100": 1}]
    for i, state in enumerate(states):
        for a, amp in state.items():
            for b, weights in state.items():
                out[unit(a, b)+("I",)] -= amp*weights
            for b, weights in states[3-i].items():
                out[unit(b, a)+("D" if i in (0, 3) else "S",)] += amp*weights
    return out


A, B = (1, 0), (0, 1)
vectors = {"a": A, "b": B, "u": (F(3, 5), F(4, 5)), "v": (F(-4, 5), F(3, 5)),
           "r": (F(12, 13), F(5, 13))}
cuts = list(combinations(range(4), 2))


def prices():
    rows = []
    for (ku, u), (kv, v) in product(vectors.items(), repeat=2):
        assert sum(a*a for a in u) == sum(b*b for b in v) == 1
        terms = coeffs(u, v)
        ranks = [cut_rank(terms, side) for side in cuts]
        count = int(all(u))+int(all(v))
        low, upper = [(8 if u == v else 9,)*2, (13, 13), (17, 19)][count]
        assert max(ranks) == low, (ku, kv, ranks)
        for sign in (lambda m: (-1)**(m[0]*m[1]), lambda m: (-1)**sum(m),
                     lambda m: (-1)**(m[0]*m[1]+m[2]*m[3])):
            signed = coeffs(u, v, sign)
            assert max(cut_rank(signed, side) for side in cuts) >= low
        dot = sum(x*y for x, y in zip(u, v))
        rows.append([ku, kv, sqrt(1-float(dot**2)), *ranks, low, upper])
    save("prices.csv", "first second distinguishability W1W2 W1B1 W1B2 W2B1 W2B2 B1B2 lower upper", rows)
    witness = coeffs(A, A, pulse_phase=True)
    assert cut_rank(witness, (0, 2)) == 9
    assert cut_rank(coeffs(A, A, pulse_phase=True, activate=False), (2,)) == 2
    return len(rows)


def sign_tests():
    cases = Counter()
    masks = list(product((0, 1), repeat=4))
    mixed = [(0, 2), (0, 3)]
    def split(signs, left):
        right = tuple(i for i in range(4) if i not in left)
        grid = np.empty((len(signs), 4, 4), dtype=np.int16)
        for k, m in enumerate(masks):
            grid[:, 2*m[left[0]]+m[left[1]], 2*m[right[0]]+m[right[1]]] = signs[:, k]
        return grid

    # There are few distinct normalized sign matrices. Use exact ranks for
    # all of them after normalizing each row and column by its first sign.
    signs = np.ones((32768, 16), dtype=np.int16)
    signs[:, 1:] = 1-2*((np.arange(32768)[:, None] >> np.arange(15)) & 1)
    def ranks(grid):
        norm = grid*grid[:, :1, :]*grid[:, :, :1]
        # The first entry always equals 1.
        unique, pos = np.unique(norm.reshape(len(grid), 16), axis=0, return_inverse=True)
        lookup = np.array([Matrix(m.reshape(4, 4).tolist()).rank() for m in unique], int)
        return lookup[pos.reshape(-1)]
    a, b = [ranks(split(signs, left)) for left in mixed]
    factors = signs[:, [8, 4, 2, 1]]
    factored = np.prod(factors[:, None, :]**np.asarray(masks)[None, :, :], axis=2)
    assert np.array_equal((a == 1) & (b == 1), (signs == factored).all(axis=1))
    assert ((a == 1) & (b == 1)).sum() == 16
    cases.update(zip(a.tolist(), b.tolist()))
    rows = []
    for (i, j), n in sorted(cases.items()):
        representative = signs[np.flatnonzero((a == i) & (b == j))[0]]
        symbol = dict(zip(masks, representative.tolist()))
        t = coeffs(A, A, symbol.get)
        assert [cut_rank(t, s) for s in mixed] == [7+i, 7+j]
        rows.append([i, j, n, 7+max(i, j)])
    save("signs.csv", "rank_13 rank_14 count cut_lower", rows)
    return sum(cases.values())


cube_tests()
print(prices(),sign_tests())
