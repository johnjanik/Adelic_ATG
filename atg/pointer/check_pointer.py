"""Finite tests for Note 48. These examples cannot verify the general theorems."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod

from pointer import chain, delay, digits, grid, removals, signs, steps


def check_kernel():
    # Three data positions and three pointer levels. The data state weights
    # are 4:2:1. Two different transpositions give the relative unitaries.
    # The normalized trace on M_3 is faithful.
    ix = range(3)
    pairs = list(product(ix, repeat=2))

    def matrix(f):
        return tuple(tuple(Q(f(i, j)) for j in ix) for i in ix)

    def mult(*args):
        a = args[0]
        for b in args[1:]:
            a = matrix(lambda i, j: sum(a[i][k]*b[k][j] for k in ix))
        return a

    def star(x):
        return matrix(lambda i, j: x[j][i])

    def trace(x):
        return sum(x[i][i] for i in ix)/3

    unit = matrix(lambda i, j: i == j)
    zero = matrix(lambda i, j: 0)
    a = matrix(lambda i, j: i == (1, 0, 2)[j])
    b = matrix(lambda i, j: i == (0, 2, 1)[j])
    d = [unit, a, mult(b, a)]
    kernel = matrix(lambda i, j: Q(1, 3))
    defect = matrix(lambda i, j: unit[i][j]-(2*a[i][j]+b[i][j])/3)
    assert mult(defect, kernel) == zero and mult(kernel, kernel) == kernel
    # At least rank two, hence the displayed one-dimensional kernel is exact.
    assert defect[0][0]*defect[1][1] != defect[0][1]*defect[1][0]

    def branch(f, i, j):
        return trace(mult(star(d[i]), f, d[j]))

    for i, j in pairs:
        assert branch(kernel, i, j) == Q(1, 3)
    # Test the defect identity by linearity on the whole pointer matrix basis.
    for i, j in pairs:
        f = matrix(lambda r, s: int((i, j) == (r, s)))
        discrepancy = sum((4 >> k)*(2*trace(f)-branch(f, k+1, k)-branch(f, k, k+1))
                          for k in range(2))
        assert discrepancy == 2*(4+2)*trace(mult(f, defect))
    print("Noncommuting pointer coefficients, kernel rank and modular factor verified.")


def check_laws():
    # Exhaust the two sign codings at finite depth, including the full word law.
    for n in range(1, 11):
        holes = removals(n)
        words = [format(i, f"0{n+2}b") for i in range(1 << (n+2))]
        visible = Counter(signs(w) for w in words)
        progressive = Counter(signs(w, holes) for w in words)
        assert visible == progressive
        for s in product((-1, 1), repeat=n):
            assert visible[s] == 3+2**n*int(-1 not in s)
        rows = grid(n)
        counts = digits(n)
        for i, row in enumerate(rows):
            assert len(row) == counts["words"]
            assert row.count(2) == (0 if i else counts["visible certified"])
            assert sum(x > 0 for x in row) == counts["candidates"]
        assert counts["conditional error"]*counts["candidate mass"] == Q(3, len(words))
        removed = set()
        for k in range(1, n+1):
            assert len(holes[k]) == 3
            for val in holes[k]:
                word = format(val, f"0{k+2}b")
                assert not any(word.startswith(old) for old in removed)
                removed.add(word)
            target = format(k, "b")[1:]
            assert any(x.startswith(target) or target.startswith(x) for x in removed)
        if n > 1:
            assert {k: holes[k] for k in range(1, n)} == removals(n-1)
    print("Sign distributions, cylinder removals and exact candidate counts through ten levels passed.")


def check_overlap():
    for h in (2, 3, 4, 6):
        r = 1-Q(1, 2**h)
        a = (2*r-1)**2
        n = 7
        # Index zero anchors the sign sequence. Enumerate all hidden signs.
        hidden, visible = Counter(), Counter()
        for eta in product((1, -1), repeat=n+1):
            weight = prod(r if x > 0 else 1-r for x in eta)
            hidden[tuple(eta[0]*x for x in eta)] += weight
        for s in product((1, -1), repeat=n):
            visible[(1,)+s] += (1-a)/2**n
        visible[(1,)*(n+1)] += a
        for name, law in (("visible", visible), ("hidden", hidden)):
            assert sum(law.values()) == 1
            for i, j in product(range(n+1), repeat=2):
                assert sum(w*s[i]*s[j] for s, w in law.items()) == (1 if i == j else a)
            for i in range(1, n+1):
                prob = sum(w for s, w in law.items() if len(set(s[1:i+1])) == 1)
                assert prob == chain(h, i)[name+" chain"]
            for gap in range(n-1):
                val = sum(w*s[1]*s[2]*s[1+gap]*s[2+gap] for s, w in law.items())
                assert val == steps(h, gap)["shared "+name]
        # Two copies with opposite shifts. Cancel the two common signs.
        for count in range(1, 5):
            prob = Q(0)
            for pair in product((1, -1), repeat=2*count):
                if len({pair[i]*pair[-1-i] for i in range(count)}) == 1:
                    prob += prod(r if x > 0 else 1-r for x in pair)
            assert prob == chain(h, count)["replicated hidden chain"]
    assert chain(4, 8)["replicated identity"] == Q(2401, 4096)
    print("Both overlap matrices, shared edges, finite chains and two-arm products passed.")


def check_delays():
    for n in range(2, 10):
        data = delay(n)
        moments = [Q(0)]*(n+1)
        second = Q(0)
        for i in range(2**(n+2)):
            word = format(i, f"0{n+2}b")
            s = (1,)+signs(word)
            g = data["skip mean"] if word[:2] == "00" else Q(0)
            if word.startswith("01") and min(s) == 1:
                g = Q(1, 2)
            assert abs(g) < 1
            for k, x in enumerate(s):
                moments[k] += x*g
            if word.startswith("10"):
                second += data["balanced coin rate"]/4
            else:
                second += g*g
        assert all(x == second == 2**n for x in moments)
    # For page 18 the circle integrals of degree at most 2n agree
    # with uniform averaging at 2n+1 roots. The Dirichlet sum there
    # is zero except at one. Verify both moment constraints exactly.
    for n in range(1, 100):
        a = Q(1, 4)
        eps = Q(1, 16*(2*n+1))
        gamma = a*eps/(1-a)
        t2 = a*(2*eps-eps**2)/(1-a)-(2*n+1)*gamma**2
        assert 0 < t2 < (1-(2*n+1)*gamma)**2
        assert a*(1-eps)+(1-a)*gamma == a
        assert a*(1-eps)**2+(1-a)*((2*n+1)*gamma**2+t2) == a
    print("Delayed controls and nearly uniform phase moments passed.")


if __name__ == "__main__":
    check_kernel()
    check_laws()
    check_overlap()
    check_delays()
