"""Reversible compensation on four arithmetic records. Run with assertions enabled."""
import argparse
import csv
from fractions import Fraction
from itertools import combinations, product
from math import log2, sqrt

import numpy as np
from scipy.linalg import expm
from sympy import SparseMatrix

if not __debug__:
    raise SystemExit("Enable assertions by running without -O.")

errors = {}


def check(name, lhs, rhs, tol=3e-12):
    diff = float(np.max(np.abs(np.asarray(lhs)-rhs)))
    assert diff < tol, (name, diff)
    errors[name] = max(errors.get(name, 0.0), diff)


def save(file, header, rows):
    with open(file, "w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                             for v in row])


# The two bits of a word's index are its working positions.
def words(i, j):
    return ["0011", "01"+i, "10"+j, "1100"]


A, B = "01", "10"
common = words(A, A)
tagged = words(B, A)
shell = {f"{i:04b}" for i in range(16) if i.bit_count() == 2}


def unit(dst, src):
    return tuple(a+b for a, b in zip(dst, src))


def mirror_terms(code, extra=None):
    # Basis I, P, Q, V, V* on each triple. Independent I, D, S on the matter site.
    terms = {("I",)*5: 1}
    for j, w in enumerate(code):
        terms[unit(w, w)+("I",)] = -1
        terms[unit(code[3-j], w)+("D" if j in (0, 3) else "S",)] = 1
    if extra:
        assert extra in shell-set(code)
        terms[unit(extra, extra)+("I",)] = -2
    return terms


def cut(terms, left):
    rows, cols, entries = {}, {}, {}
    for labels, value in terms.items():
        lkey = tuple(x for j, x in enumerate(labels) if j in left)
        rkey = tuple(x for j, x in enumerate(labels) if j not in left)
        i, j = rows.setdefault(lkey, len(rows)), cols.setdefault(rkey, len(cols))
        entries[i, j] = value
    return int(SparseMatrix(len(rows), len(cols), entries).rank())


def three_neighbors(weights):
    """Find three terms forming the linear coefficient of one product curve."""
    for center in (f"{i:04b}" for i in range(16)):
        near = [w for w in weights if sum(x != y for x, y in zip(w, center)) == 1]
        if len(near) < 3:
            continue
        near = sorted(near)[:3]
        slopes = [0]*4
        for w in near:
            j = next(i for i in range(4) if center[i] != w[i])
            slopes[j] = weights[w]
        assert sum(bool(t) for t in slopes) == 3
        # Check the derivative on the entire dictionary of binary words.
        for bits in product("01", repeat=4):
            w = "".join(bits)
            changes = [i for i in range(4) if center[i] != w[i]]
            derivative = slopes[changes[0]] if len(changes) == 1 else 0
            assert derivative == (weights[w] if w in near else 0)
        return center
    return None


def controller_terms(leak):
    terms = {("I",)*4: 1}
    # The first two factors below stand for a single nonidentity product
    # projector, independent of the identity on both sites.
    control = ("P", "Q") if leak else ("active", "active")
    for src in (A, B):
        terms[control+unit(src, src)] = -1
        terms[control+unit(src[::-1], src)] = 1
    return terms


def price_tests():
    rows = []
    for i, j in product((A, B), repeat=2):
        code = words(i, j)
        for extra in [None]+sorted(shell-set(code)):
            t = mirror_terms(code, extra)
            weights = {w: 1 for w in code}
            if extra:
                weights[extra] = 2
            center = three_neighbors(weights)
            upper = 5+len(weights)-int(center is not None)
            ranks = [cut(t, set(s)) for s in combinations(range(4), 2)]
            best = max(cut(t, {k for k in range(4) if mask & (1 << k)})
                       for mask in range(1, 16))
            predicted = 8 if i == j and not extra else 9
            assert best == max(ranks) == upper == predicted
            rows.append([i, j, extra or "-", center or "-", *ranks, best, log2(best)])
    save("prices.csv", "B01 B10 sign center W1W2 W1B1 W1B2 W2B1 W2B2 B1B2 rate_base bits", rows)
    for leak in (True, False):
        t = controller_terms(leak)
        assert cut(t, {2}) == cut(t, {3}) == len(t) == 5
    return len(rows)


if __name__ == "__main__":
    print(price_tests(), "exact price certificates")
