"""Resolve the original P,Q pulse labels, with a neutral address qubit.

Each basis entry is (level, address). Supports and modular weights are
checked separately. Linear restriction of a copied basis record is a
different task from sampling a classical output with new randomness.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv
import numpy as np

HERE = Path(__file__).resolve().parent


def basis(counts):
    return [(i, k) for i, n in enumerate(counts) for k in range(n)]


def sector(u, v):
    records = set(product(basis(u), basis(v), basis(u), basis(v)))
    mixed = {r for r in records if r[0][0] == r[1][0] and r[2][0] == r[3][0]}
    like = {r for r in records if r[0][0] == r[2][0] and r[1][0] == r[3][0]}
    assert len(mixed) == sum(a*b for a, b in zip(u, v))**2
    assert len(like) == sum(a*a for a in u)*sum(b*b for b in v)
    return mixed, like


def swap(r, a, b):
    s = list(r)
    s[a] = (r[b][0], r[a][1])
    s[b] = (r[a][0], r[b][1])
    return tuple(s)


def controlled(r):
    return swap(r, 0, 3) if r[2][1] else swap(r, 1, 2)


def charge(r):
    return sum(x for x, _ in r)


def check_pulse():
    # Active levels have equal trace and arithmetic weights 1:2.
    ident = np.eye(2, dtype=int)
    v = np.array([[0, 0], [1, 0]])
    x = np.kron(v, v.T) + np.kron(v.T, v)
    eq = np.eye(4, dtype=int) - x@x
    s = eq+x
    assert np.array_equal(eq, np.diag([1, 0, 0, 1]))
    assert np.array_equal(s@s, np.eye(4))
    h = np.diag([1, 2, 2, 4])
    assert np.array_equal(s@h, h@s)
    s23 = np.kron(ident, np.kron(s, ident))
    m = np.kron(eq, eq)
    l = np.diag([int(a == c and b == d) for a, b, c, d in product(range(2), repeat=4)])
    assert np.array_equal(s23@m@s23, l)
    mixed, like = sector((1, 1), (1, 1))
    assert {swap(r, 1, 2) for r in mixed} == like
    print("Identical binary marks: neutral middle exchange sends all four records onto the target")

    mixed, like = sector((1, 2), (1, 1))
    assert sorted(Counter(map(charge, mixed)).items()) == [(0, 1), (2, 4), (4, 4)]
    assert sorted(Counter(map(charge, like)).items()) == [(0, 1), (2, 5), (4, 4)]
    assert len({swap(r, 1, 2) for r in mixed} & like) == 8
    ambient = list(product(basis((2, 2)), repeat=4))
    for r in ambient:
        assert controlled(controlled(r)) == r and charge(controlled(r)) == charge(r)
    image = {controlled(r) for r in mixed}
    missing = ((1, 1), (0, 0), (1, 1), (0, 0))
    assert image == like - {missing}
    print("Marked neutral tags: ordinary exchange covers 8 of 10, controlled exchange covers 9 of 10")
    print("Missing target (level, tag)", missing)
    # One extra copy of the equality tensor and a projection suffice on one block.
    # The two local legs use exactly the same 0/1 selection.
    copies = sorted(image) + [missing]
    h = np.eye(18, dtype=int)[list(range(10))]
    assert set(copies) == like and np.array_equal(h@h.T, np.eye(len(like)))


def clocks():
    # Reference label law q=(1,2)/3. Matter x has weights (1,2),
    # matter y is scalar. Boundary m_y=(1,1), m_x=(1,2**power).
    q = [F(1,3), F(2,3)]
    weights = (1, 2)
    for power in range(3):
        mx = (1, 2**power)
        my = (1, 1)
        bx = [z/n for z,n in zip(q,mx)]
        by = [z/n for z,n in zip(q,my)]
        mixed, like = sector(weights, mx)
        # Exchange i=0, j=1 on the two boundary copies and one matter copy.
        # Test the actual commutator with the diagonal product density.
        bare = (bx[1]*by[0])/(bx[0]*by[1])
        gain = bare*F(weights[1],weights[0])
        assert (gain == 1) == (len(mixed) == len(like)) == (power == 1)
        assert (bare == 1) == (power == 0)
        h = np.diag(np.array([bx[i]*by[j]*weights[k] for (i,a),(j,b),k in
                                product(basis(mx),basis(my),range(2))], dtype=object))
        states = list(product(basis(mx),basis(my),range(2)))
        op = np.zeros_like(h)
        op[states.index(((1,0),(0,0),1)), states.index(((0,0),(1,0),0))] = 1
        assert (h@op == gain*(op@h)).all()
        yield [power,len(mixed),len(like),str(bare),str(gain),str(F(power,6))]


def common_address(u_factor, v_factor, d):
    # A conditional construction with common label and within-label address.
    def species(n):
        return [(i,k,t) for i,k in basis(d) for t in range(n)]
    u, v = species(u_factor), species(v_factor)
    rec = list(product(u,v,u,v))
    source = {r for r in rec if r[0][0] == r[1][0] and r[2][0] == r[3][0]}
    target = {r for r in rec if r[0][0] == r[2][0] and r[1][0] == r[3][0]}
    def move(r):
        a,b,c,e = r
        return (a, c[:2]+b[2:], b[:2]+c[2:], e)
    assert {move(r) for r in source} == target
    assert all(move(move(r)) == r for r in rec)
    print("Common address with factors", u_factor,v_factor,"and counts",d,
          "permutes",len(source),"matches")


if __name__ == "__main__":
    check_pulse()
    common_address(2,3,(1,2,1))
    with (HERE/"clocks.csv").open("w",newline="") as out:
        writer = csv.writer(out,lineterminator="\n")
        writer.writerow("power mixed like bare_ratio dressed_ratio entropy_bits_at_p1_half".split())
        for row in clocks():
            print("Clock control", *row)
            writer.writerow(row)
