"""Finite checks for Adelic ATG 34 using exact integer and rational matrices."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, log2, isclose, prod
from pathlib import Path
import sys

import replicas as r

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "phase"))
import phase


def combine(*terms):
    row = defaultdict(int)
    for scalar, source in terms:
        for j, value in source.items():
            row[j] += scalar * value
    return {j: v for j, v in row.items() if v}


def rank(rows):
    """Sparse fraction-free elimination on integer rows."""
    pivots = {}
    for source in rows:
        row = source
        while row:
            j = min(row)
            if j not in pivots:
                pivots[j] = row
                break
            u = pivots[j]
            row = combine((u[j], row), (-row[j], u))
            if row:
                div = gcd(*row.values())
                row = {j: v//div for j, v in row.items()}
    return len(pivots)


def controls():
    for e in [F(0), F(1, 8), F(1, 4), F(3, 8), F(1, 2)]:
        for n in range(1, 8):
            # Integrate the common threshold on the exact three intervals.
            law, conditional = Counter(), Counter()
            probes = [(e, F(0)), (1-2*e, F(1, 2)), (e, F(1))]
            for z in product([0, 1], repeat=n):
                for mass, t in probes:
                    f = [e+(1-2*e)*v for v in z]
                    y = tuple(int(t <= x) for x in f)
                    law[y] += mass/2**n
                    conditional[z[0]] += y[0]*mass/2**(n-1)
            assert (conditional[0], conditional[1]) == (e, 1-e)
            assert sum(law.values()) == 1
            per_word = r.settings(n, e)
            d = r.disagreement(e)
            for y in product([0, 1], repeat=n):
                k = sum(y)
                assert law[y] == per_word[k] >= (d/2)**max(k, n-k)
                if n > 1:
                    assert law[y[:-1]+(0,)] + law[y[:-1]+(1,)] == r.settings(n-1, e)[sum(y[:-1])]
            if n > 1:
                assert sum(v for y, v in law.items() if y[0] != y[1]) == d == (1-2*e)/2
            if e == 0:
                assert all(p == F(1, 2**n) for p in per_word)
            if e == F(1, 2):
                assert sum(p > 0 for p in per_word) == 2


def grid():
    L, W = phase.matrix(3, 3)
    n = len(W)
    assert (n, L) == (64, 16)
    D = [{(i, i): 1} for i in range(n)]
    # Compute L^2 A_a by summing outer products of W rows by valuation.
    A = [defaultdict(int) for _ in range(7)]
    for i, row in enumerate(W):
        cls = (i & -i).bit_length()-1 if i else 6
        for u, x in row.items():
            for v, y in row.items():
                A[cls][u, v] += x*y
    A = [combine((1, a)) for a in A]
    unit = {(i, i): 1 for i in range(n)}
    assert combine(*[(1, a) for a in A]) == combine((L**2, unit))
    assert rank(A) == 7 and rank(D+A) == 65
    ball = combine(*[(1, a) for a in A[2:]])
    assert rank(D+[ball]) == 65
    trace = [sum(a.get((i, i), 0) for i in range(n)) for a in A]
    assert sum(trace[2:]) == n*L**2//4
    # Numerators of K_ia over 2 N L^2 for the normalized trace reference.
    K = [[combine((trace[j], d), (1, a)) for j, a in enumerate(A)] for d in D]
    assert rank(k for row in K for k in row) == 65
    for i, row in enumerate(K):
        result = combine(*[(1, v) for v in row], (-L**2, unit))
        assert result == combine((n*L**2, D[i]))
    for j, a in enumerate(A):
        result = combine(*[(1, row[j]) for row in K], (-trace[j], unit))
        assert result == combine((n, a))
    # Input graph of the generated matrix algebra.
    graph = [set() for _ in D]
    for a in A:
        for i, j in a:
            graph[i].add(j)
    unseen, blocks = set(range(n)), []
    while unseen:
        nodes = {min(unseen)}
        while True:
            extended = nodes.union(*(graph[i] for i in nodes))
            if nodes == extended:
                break
            nodes = extended
        unseen -= nodes
        blocks.append(len(nodes))
    assert sorted(blocks) == [1]*24 + [4, 4, 16, 16]
    assert sum(x*x for x in blocks) == 568
    for sign, expected in [(1, F(5, 8)), (-1, F(1, 8))]:
        z = phase.local_inputs(3, 3, sign)
        p = phase.ball_probability(3, phase.apply_scaled(W, z))
        k = sum(v*z[x]*z[y] for row in K for a in row[2:] for (x, y), v in a.items())
        assert F(k, 4*2*n*L**2) == expected
        assert r.paired(p) == (expected, 1-expected, F(sign+1, 2))


def tensor(*rows):
    result = {(): 1}
    for row in rows:
        result = {k+(i,): x*y for k, x in result.items() for i, y in row.items()}
    return result


def hidden():
    # Scaled effects from a 3-4-5 rotation. All have equal trace.
    D = [{0: 25}, {3: 25}]
    O = [{0: 9, 1: 12, 2: 12, 3: 16}, {0: 16, 1: -12, 2: -12, 3: 9}]
    for n in [1, 2, 3]:
        words = list(product(range(2), repeat=n))
        for pattern in ("shared", "independent", "threshold", "single", "even"):
            weights = {"shared": [int(len(set(w)) == 1) for w in words],
                       "independent": [1]*len(words),
                       "threshold": [2+2**n*(len(set(w)) == 1) for w in words],
                       "single": [int(sum(w) == 1) for w in words],
                       "even": [int(sum(w) % 2 == 0) for w in words]}[pattern]
            known = [tensor(*[d[i] for d, i in zip([O if v else D for v in w], ix)])
                     for w, p in zip(words, weights) if p for ix in words]
            erased = []
            for i, a in product(words, repeat=2):
                pairs = [(D[x], O[y]) for x, y in zip(i, a)]
                erased.append(combine(*[(p, tensor(*(z[v] for z, v in zip(pairs, w))))
                                         for w, p in zip(words, weights) if p]))
            assert rank(known) == rank(erased) == rank(known+erased)
            if pattern == "shared":
                assert rank(erased) == 2*2**n-1
            if pattern in ["independent", "threshold"]:
                assert rank(erased) == 3**n
    # The full symmetrizer adds only one unordered mixed direction at n=2.
    batch = [tensor(x, y) for family in (D, O) for x, y in product(family, repeat=2)]
    symmetric = [combine((1, tensor(x, y)), (1, tensor(y, x))) for x in D for y in O]
    assert rank(batch) == 7 and rank(batch+symmetric) == 8
    assert rank(batch+symmetric+[tensor(D[0], O[0])]) == 9


def swap_subgroups():
    """Enumerate subgroups by adjoining one generator. Check all symmetric towers to 5."""
    towers = [()]
    for n in range(1, 6):
        trivial = frozenset({0})
        groups, stack = {trivial}, [trivial]
        while stack:
            H = stack.pop()
            for a in range(1 << n):
                if a not in H:
                    larger = H.union(x ^ a for x in H)
                    if larger not in groups:
                        groups.add(larger)
                        stack.append(larger)

        def swap(x, i, j):
            return x ^ ((1 << i) | (1 << j)) if (x >> i ^ x >> j) & 1 else x

        compatible = set()
        for H in groups:
            if len(H) == 1:
                continue
            if any(swap(x, i, j) not in H for x in H for i, j in combinations(range(n), 2)):
                continue
            assert sum(x & 1 for x in H)*2 == len(H)
            assert Counter(x ^ y for x in H for y in H) == {x: len(H) for x in H}
            compatible.add(H)
        towers = [t+(H,) for t in towers for H in compatible
                  if not t or frozenset(x >> 1 for x in H) == t[-1]]
        if n == 3:
            assert any(t[-1] == {0, 3, 5, 6} for t in towers)
            assert len(towers) == 3
        if n == 4:
            assert all(t[2] != {0, 3, 5, 6} for t in towers)
    # The top even-parity subgroup can exist at the last finite level.
    # Deleting that level leaves just two distinct histories.
    prefixes = {t[:-1] for t in towers}
    assert len(prefixes) == 2
    for t in prefixes:
        shared = t[1] == {0, 3}
        for n, H in enumerate(t, 1):
            assert H == ({0, 2**n-1} if shared else set(range(2**n)))
            if n >= 2:
                contrast = sum((-1)**((w & 3).bit_count()) for w in H)
                assert contrast == (len(H) if shared else 0)


def depth_control():
    # Each mark chooses one of two switches. Conditional on the marks,
    # the word law is Haar on a subgroup and convolution preserves it.
    for n in range(1, 7):
        total = Counter()
        for marks in product([0, 1], repeat=n):
            law = Counter(tuple(bits[z] for z in marks) for bits in product([0, 1], repeat=2))
            for w, count in law.items():
                total[w] += F(count, 4*2**n)
            convolution = Counter()
            for x, a in law.items():
                for y, b in law.items():
                    convolution[tuple(i ^ j for i, j in zip(x, y))] += a*b
            assert convolution == {word: 4*count for word, count in law.items()}
            if n >= 2:
                factor = sum((-1)**(w[0]+w[1])*a for w, a in law.items())
                assert factor == 4*(marks[0] == marks[1])
        for word in product([0, 1], repeat=n):
            assert total[word] == r.settings(n, F(1, 4))[sum(word)]
        if n == 2:
            eta = sum((-1)**sum(w)*a for w, a in total.items())
            assert eta == F(1, 2) and eta*eta != eta


def grouping():
    for binary, m in [(False, 7), (True, 2)]:
        for n in range(1, 13):
            for block in range(1, n+1):
                sizes, count, cost = r.block_ranks(n, block, binary)
                assert sum(sizes) == n
                assert count == prod(64**s + m**s - (m-1)**s for s in sizes)
                assert isclose(cost, log2(count)/n - 6, abs_tol=3e-15)
                if block == n:
                    assert count == 64**n + m**n - (m-1)**n
                if block == 1:
                    assert count == 65**n
    assert r.block_ranks(2, 2)[1] == 4109
    assert r.block_ranks(2, 1)[1] == 4225


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the assertions.")
    controls()
    print("Passed local calibration, deletion, disagreement and word bounds.")
    grid()
    print("Verified the 64-cell matrix, paired rows, probabilities, ranks and 568 dimensions.")
    hidden()
    print("Verified hidden setting ranks for five laws and the pooled two-trial example.")
    swap_subgroups()
    print("Verified symmetric swap subgroups through five pairs and the parity obstruction.")
    depth_control()
    print("Verified idempotence before forgetting the depths and overlap 1/2.")
    grouping()
    print("Passed block rank and logarithmic rate checks.")
