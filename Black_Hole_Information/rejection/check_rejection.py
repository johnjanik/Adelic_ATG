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


if __name__ == "__main__":
    cube_tests()
