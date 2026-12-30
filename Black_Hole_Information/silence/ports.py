"""Exact finite checks for the warm eight-position detector. Requires SymPy."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial
import csv
import sympy as sp

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def write(name, columns, rows):
    with open(name+".csv", "w", encoding="utf8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


# Ordinary binary order. L_a |b> = (-1)^(parity(mask[a] AND b)) |b XOR a>.
MASK = (0, 1, 3, 6, 7, 4, 5, 2)


def sign(a, b):
    return (-1)**((MASK[a] & b).bit_count() % 2)


I = sp.eye(8)
L = [sp.Matrix(8, 8, lambda i, b: sign(a, int(b)) if i == a ^ int(b) else 0) for a in range(8)]


def rank2(rows):
    basis = {}
    for v in rows:
        while v:
            p = v.bit_length()
            if p in basis:
                v ^= basis[p]
            else:
                basis[p] = v
                break
    return len(basis)


def signs(shifts):
    # Over F2, a variable for each sign relative to a known Clifford frame.
    idx = {(a, b): 1 << (8*i+b) for i, a in enumerate(shifts) for b in range(8)}
    equations = [idx[a, b] ^ idx[a, a ^ b] for a, b in idx]
    for a, d in combinations(shifts, 2):
        for b in range(8):
            equations.append(idx[a, b] ^ idx[d, b ^ a] ^ idx[d, b] ^ idx[a, b ^ d])
    gauge = [sum(v for (i, b), v in idx.items() if i == a) for a in shifts]
    gauge += [sum(v for (a, b), v in idx.items() if k in (b, b ^ a)) for k in range(8)]
    assert all((v & eq).bit_count() % 2 == 0 for v in gauge for eq in equations)
    nullity = len(idx)-rank2(equations)
    assert nullity == rank2(gauge) == len(shifts)+4
    return 2**nullity


def algebra():
    assert L[0] == I
    for a in range(1, 8):
        assert L[a].T == -L[a] and L[a]**2 == -I
        for b in range(1, a):
            assert L[a]*L[b]+L[b]*L[a] == sp.zeros(8)
    for a, b in combinations(range(1, 8), 2):
        for c in (a, b):
            assert L[a]*L[b]*I[:, c] == sign(a, b)*L[a ^ b]*I[:, c]
    lines = [(a, b, a ^ b) for a in range(1, 8) for b in range(1, 8)
             if a < b and a < a ^ b and sign(a, b) == 1]
    assert len(lines) == 7
    for a, b, c in lines:
        assert sign(b, c) == sign(c, a) == 1
    write("shifts", "shift mask "+" ".join("start_"+str(i) for i in range(8)),
          [[a, MASK[a]]+[("+" if sign(a, b) == 1 else "-")+str(a ^ b) for b in range(8)]
           for a in range(1, 8)])
    print("Oriented multiplication triples", lines)
    assert all(signs(A) == 512 for A in combinations(range(1, 8), 5))
    assert signs(range(1, 8)) == 2048
    print("21 five-shift sets, 512 signings each. Full frame has 2048 signings.")
    # Pair containment in triples of five candidates.
    edges = list(combinations(range(5), 2))
    triples = list(combinations(range(5), 3))
    R = sp.Matrix([[int(set(e) <= set(t)) for e in edges] for t in triples])
    assert abs(R.det()) == 48
    for j in range(5):
        g = sp.Matrix([int(j in e) for e in edges])
        assert R*g == 2*sp.Matrix([int(j in t) for t in triples])
    print("Triple versus pair incidence determinant", R.det())


def rational():
    rows = []
    for r in (3, 2, 1):
        for S in combinations(range(1, 2*r), r):
            G = sum((L[j] for j in S), sp.zeros(8))
            assert G**2 == -r*I
            U = (2*I+G)*(2*I-G).inv()
            a, b = F(4-r, 4+r), F(4, 4+r)
            assert U == a*I+b*G and U.T*U == I
            for i in range(8):
                for j in range(8):
                    expected = a if not j else b*sign(j, i) if j in S else 0
                    assert U[i ^ j, i] == expected
        rows.append((r, comb(2*r-1, r), a, b, a*a, b*b, F(1, 1)/(1-a*a)))
    write("rational", "pairs valid_sets return_amp edge_amp silence_prob edge_prob expected_tries", rows)
    assert rows[0][-1]+rows[1][-1] == F(103, 48)
    print("Exact Cayley rotations at all 8 starts, 14 valid sets. Mean tested rounds 103/48.")


def full_matching():
    # Enumerate all possible pivot paths. Within an order, the scalar
    # for a successful port depends on the port and initial pointer only.
    def paths(w, slots):
        if len(slots) == 2:
            yield (tuple(sorted(slots)),), F(1)
            return
        h = min(slots)
        for j in sorted(slots-{h}):
            if (j in w) != (h in w):
                for rest, p in paths(w, slots-{j, h}):
                    yield ((h, j),)+rest, p/F(len(slots)//2)
    hits = {}
    for w in combinations(range(6), 3):
        accepted = list(paths(w, set(range(6))))
        assert len(accepted) == factorial(3)
        for m, p in accepted:
            assert p == F(1, 6)
            hits.setdefault(m, set()).add(w)
    assert len(hits) == 15 and all(len(v) == 8 for v in hits.values())
    print("20 words, 6 branches each, 15 matching outcomes, 8 coherent words per branch.")


if __name__ == "__main__":
    algebra()
    rational()
    full_matching()
