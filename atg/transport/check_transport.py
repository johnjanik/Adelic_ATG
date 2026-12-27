"""Finite checks for Note 39. Requires only Python 3.10 or later."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, log2, pi, sqrt

import transport as tr


def near(a, b, eps=1e-11):
    assert abs(a-b) <= eps, (a, b)


def law_check():
    # Enumerate primitive residues modulo AB, independently of the product law.
    for a, b in product(range(1, 10), repeat=2):
        if gcd(a, b) != 1:
            continue
        n = a*b
        raw = Counter(gcd(a, v)*gcd(b, u)
                      for u, v in product(range(n), repeat=2)
                      if gcd(u, v, n) == 1)
        exact = {d: F(k, sum(raw.values())) for d, k in raw.items()}
        assert tr.cancellation(n) == exact
        near(tr.survival(F(a, b)), tr.survival(F(b, a)))
    near(tr.survival(F(2)), 1/sqrt(2))


def packet_check():
    for L in (1, 7, 13, 30):
        grid = {F(a, b) for a in range(1, L+1) for b in range(1, L+1)
                if b <= a < 2*b}
        for r in (F(1), F(3, 2), F(2, 3), F(12, 11), F(5, 7)):
            n, k, val = tr.finite(r, L)
            moving = {q for q in grid if r*q in grid}
            assert len(grid) == n and len(moving) == k
            near(val, sum(sqrt(q*(r*q)) for q in moving)/float(sum(grid)))
            # The estimate on page 5 is uniform, also for small heights.
            a, b = r.numerator, r.denominator
            assert k*max(a, b) <= L**2*len(tr.cancellation(a*b))
    n, k, val = tr.finite(F(12, 11), 192)
    assert (n, k) == (5615, 805)
    near(val, .1439957641, 5e-11)
    for r in (F(12, 11), F(7, 6), F(4, 3), F(5, 4)):
        near(tr.finite(r, 600)[2], tr.overlaps(r)[0], .004)
    assert tr.box_overlap(3, F(3, 2)) == F(3, 8)
    assert tr.box_overlap(5, F(3, 2)) == F(411, 1024)
    assert tr.box_overlap(5, F(12, 11)) == 0
    assert tr.box_overlap(5, F(1)) == 1
    assert tr.distances(F(1)) == (0.,)*4
    for j in range(1, 200):
        r = tr.ratio(j)
        assert tr.vp(r.numerator)-tr.vp(r.denominator) == 1
        dh, db, ds, dp = tr.distances(r)
        near(db**2 + ds**2, 4.)
        near(dp, sqrt(2))
        assert db <= dh <= dp < ds
        near(tr.overlaps(r)[0], tr.overlaps(1/r)[0])


def local_map_check():
    # On the parity bit and the recorded bit the local map is an involution.
    flip = lambda a, b: (a, b ^ a)
    for a, b, shift in product(range(2), repeat=3):
        assert flip(*flip(a, b)) == (a, b)
        assert (a ^ shift, b ^ a) == flip(a ^ shift, b ^ shift)
        assert (-1)**(a ^ shift) == (-1)**a * (-1)**shift
    for m in (3, 4, 5, 7):
        R, primes = tr.box_parameters(m)
        assert R >= m*m and R < 4*m*m
        assert sqrt(R**len(primes)).is_integer()
        E = {a for a in range(-R//2, R//2+1) if a}
        for k in range(-10, 11):
            assert len(E ^ {a+k for a in E}) <= 4*abs(k)


def average_check():
    labels, rank, w = tr.average(3, 1)
    expect = {(sign*j, (sign*v,)) for j, v in [(-3, 2), (-5, 3), (-8, 5),
                                                (-11, 7)] for sign in (-1, 1)}
    assert set(labels) == expect and rank == 8 and w == F(1, 8)
    labels, rank, w = tr.average(5, 1)
    assert len(labels) == 2050 and rank == 243 and w == F(1, 2048)
    # Check the strict dyadic cutoff by exact integer arithmetic.
    for m, level in product((3, 5), (1, 2)):
        R, primes = tr.box_parameters(m)
        selected = set(tr.selected(m, level))
        n = 2**(level+1)
        for exps, alpha in tr.box(m):
            j = -round(alpha)
            r = F(2)**j
            for p, a in zip(primes, exps):
                r *= F(p)**a
            assert ((j, exps) in selected) == (F(1, 2) < r**n < 2)
            if (j, exps) in selected:
                assert (-j, tuple(-a for a in exps)) in selected
    # Hybrid character evaluation on the projected shifts. Compare a finite
    # product of the two separate factors with a direct Mellin phase.
    for i, h in product(range(3), repeat=2):
        u, v = 2*pi*i/3, 2*pi*h/3
        for j, (a,) in expect:
            near(exp(1j*u*j)*exp(1j*v*a*log2(3)),
                 exp(1j*(u-v)*j)*exp(1j*v*log2(F(2)**j*F(3)**a)))


if __name__ == "__main__":
    law_check()
    packet_check()
    local_map_check()
    average_check()
    print("Passed primitive residue, exact overlap, exponent box, sign, bit, "
          "rank, dyadic window and character checks.")
