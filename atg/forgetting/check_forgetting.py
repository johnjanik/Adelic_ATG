"""Finite checks for Note 51. The operator-algebraic implications need the proofs."""
from cmath import exp, pi
from fractions import Fraction as Q
from itertools import product
from math import isclose, log

from forgetting import finite, lines, moment, probe, threshold, uniform, witness_moment


def four_arms():
    labels = (Q(1), Q(2), Q(1, 2), Q(3), Q(1, 3), Q(3, 2), Q(2, 3))
    gamma = {max(q, 1/q): Q(1, 8*max(q.numerator, q.denominator)**2) for q in labels}
    gamma[Q(1)] = Q(1)
    for mask in product((False, True), repeat=4):
        survive = []
        for a, b, c, d in product(*(labels if x else (1,) for x in mask)):
            if a*b == c*d == a*c == 1:
                assert (a, b, c, d) == (Q(1)/b, b, b, Q(1)/b)
                v = Q(1)
                for x in (a, b, c, d):
                    v *= gamma[max(x, Q(1)/x)]
                assert v == gamma[max(b, Q(1)/b)]**4
                survive.append(b)
        assert set(survive) == (set(labels) if all(mask) else {1})
    print("All 16 choices of perturbed arms and their rational graph coefficients passed.")


def control(kind):
    if kind == "parity":
        return [[1, 1, 1, -1], [1, -1, 1, 1]]
    return [[1 - 2*(t == (d if kind == "eight" else 0)) for t in range(8)]
            for d in range(8)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def star(a):
    return [[x.conjugate() for x in row] for row in zip(*a)]


def modular_average(signs, u):
    # Two eigenprojections give H^i exactly up to evaluating scalar logs.
    v, w = exp(1j*log(1+u)), exp(1j*log(1-u))
    mean = [[0j, 0j], [0j, 0j]]
    for sign in signs:
        a, b = (v+w)/2, sign*(v-w)/2
        clock = [[a, b], [b, a]]
        z = mul(mul(clock, [[1, 0], [0, -1]]), star(clock))
        for i, j in product(range(2), repeat=2):
            mean[i][j] += z[i][j]/len(signs)
    return sum(abs(x)**2 for row in mean for x in row)


def check_probes():
    for kind in ("eight", "common", "parity"):
        rows = control(kind)
        words = list(zip(*rows))
        # A column determines the ratio table up to a common sign.
        classes = {tuple(x*col[0] for x in col) for col in words}
        assert len(classes) == {"parity": 2, "common": 1, "eight": 8}[kind]
        for experiment in ("static", "proper", "transported"):
            for delta in (Q(1, 32), Q(1, 4), Q(3, 8), Q(7, 16)):
                v = probe(kind, delta, experiment)
                u = float(delta**2) if experiment != "proper" else 0
                deficit = gap = 0
                for x, y in product(rows, repeat=2):
                    signs = [a*b for a, b in zip(x, y)] if experiment == "transported" else [1]
                    g = sum(signs)/len(signs)
                    # Entropy of the middle block at output, subtracted from input.
                    def relative(z):
                        return sum((1+t)*log(1+t) for t in (-z, z))
                    gap += relative(u) - relative(u*g)
                    deficit += 2 - modular_average(signs, u)
                assert isclose(gap*2/(9*len(rows)**2), v["entropy loss in nats"], abs_tol=1.e-14)
                assert isclose(deficit*2/(9*len(rows)**2), v["modular defect"], abs_tol=1.e-14)
    print("Transported, static and proper tests matched explicit modular rotations and entropy.")


def commuting_checks():
    def projector(f):
        return [[Q(x*y, len(f)) for x in f] for y in f]
    for a in range(17):
        f = [-1]*a + [1]*(16-a)
        p, q = projector([1]*16), projector(f)
        pq, qp = mul(p, q), mul(q, p)
        defect = sum((x-y)**2 for row, col in zip(pq, qp) for x, y in zip(row, col))
        assert defect == 2*lines(abs(Q(sum(f), 16)))["commutator squared"]
    rows = control("parity")
    for n in range(1, 9):
        for bits in product((0, 1), repeat=n):
            for minus in product((0, 1), repeat=n-1):
                # Last exponent balances the signed sum.
                ks = list(minus) + [-sum(minus)]
                exponent = sum(d*k for d, k in zip(bits, ks))
                for t in range(4):
                    sign = 1
                    for d, k in zip(bits, ks):
                        if k % 2:
                            sign *= rows[d][t]
                    assert sign == (-1)**((t % 2)*exponent % 2)
    # Every cyclic unit action preserves both lines, hence so does any subgroup average.
    for h in range(1, 16, 2):
        perm = [((h*(2*t+1)) % 16 - 1)//2 for t in range(8)]
        for f in ([1]*8, [1, -1]*4):
            assert projector(f) == projector([f[t] for t in perm])
    print("Projection commutators, neutral parity words and the unit actions at two passed.")


def threshold_checks():
    for n in range(1, 41):
        cut = Q(n+2, 2*(n+1))
        assert threshold(cut, n)["guaranteed"]
        assert threshold(cut, n)["first sufficient count"] == n
        for b in range(10):
            beta = Q(b, 10*(n+1))
            v = threshold((1+beta)/2, n)
            assert not v["guaranteed"] and v["density floor"] >= 0
            length = v["Fejer length"]
            for j in range(-n, n+1):
                assert witness_moment(n, beta, length, j) == int(j == 0)
    # Independently integrate (8) on a grid too large for aliasing at the tested orders.
    for n, a in ((1, Q(2, 3)), (3, Q(3, 5)), (6, Q(11, 20))):
        v = threshold(a, n)
        length, beta = v["Fejer length"], float(2*a-1)
        count = 4*(length+n)
        samples = []
        for i in range(count):
            z = exp(2j*pi*i/count)
            h = 1 - (n+1)*beta
            for j in range(1, n+1):
                w = z*exp(-2j*pi*j/(n+1))
                h += beta*abs(sum(w**k for k in range(length)))**2/length
                h -= (2*beta/length)*j*(z**j).real
            assert h >= -1.e-12
            samples.append((z, h))
        for j in range(n+1):
            assert abs(beta+sum(z**j*h for z, h in samples)/count-int(j == 0)) < 2.e-12
    print("400 sharpness witnesses and independent quadrature of the densities passed.")


def approximation_checks():
    for length in range(2, 121):
        best = Q(0)
        for n in range(1, length):
            best = max(best, lines(moment(n, length))["commutator squared"])
            v = finite(n, length)
            assert v["maximum squared commutator"] == best <= Q(n, length)
            assert v["variance"] == Q(1, 2) - Q(1, 8*length**2)
    r = uniform()
    assert r["strict mass threshold"] == Q(73, 128)
    assert r["common phase probability at least"] == Q(63, 64)
    assert r["identity flag at least"] == Q(187, 320)
    assert not uniform(Q(73, 128))["guaranteed"]
    assert not threshold(Q(1, 2), 10000)["guaranteed"]
    print("All 7,140 finite-precision maxima through length 120 and uniform bounds passed.")


if __name__ == "__main__":
    four_arms()
    check_probes()
    commuting_checks()
    threshold_checks()
    approximation_checks()
