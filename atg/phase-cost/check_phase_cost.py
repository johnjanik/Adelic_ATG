#!/usr/bin/env python3
"""Finite checks for Note 53. The proofs in the note cover the limiting claims."""
import math
import sys
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

sys.dont_write_bytecode = True
import numpy as np
import phase_cost as v


def close(x, y, tol=2e-12):
    assert math.isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y)


def volumes():
    # Count admissible finite z modulo a common multiple instead of using D_q.
    n = 9
    period = math.lcm(*range(1, n+1))
    for q in (Q(2), Q(3, 2), Q(9, 7), Q(5, 3), Q(4)):
        a, b = q.numerator, q.denominator
        for mid in (True, False):
            d = math.sqrt(2) if mid else 2.
            stops = sorted({1., n/q, d, max(1., d/q)}
                           | {i/a for i in range(a, n*b)})
            pieces = []
            for low, high in zip(stops, stops[1:]):
                x = (low+high)/2
                L = math.lcm(*range(1, math.floor(x)+1))
                M = math.lcm(*range(1, math.floor(x*q)+1))
                count = sum(a*z % L == 0 and b*z % M == 0 for z in range(period))
                pieces.append((x < d <= x*q, count*math.log(high/low)/period))
            total = sum(m for _, m in pieces)
            data = v.shell(q, n, mid)
            close(data["section integral"], total)
            close(data["one-arm crossing"], sum(m for c, m in pieces if c)/total)
            missing = v.shell(q, 100, mid)["section integral"] - total
            assert 0 <= missing <= data["omitted integral upper bound"]
    close(v.THETA, .251540663975)
    close(v.phase_cost(float(v.source(Q(2), v.THETA)))*1e12, .968153, 2e-4)
    assert 0 < v.source(Q(101, 100)) < v.source(Q(2))
    close(v.shell(Q(2), midpoint=True)["pair mismatch"], .497773852904)
    print("Arithmetic shell integrals, graph crossings and source amplitudes passed.")


def example():
    # The actual rational orbit with the finite coordinates 4,2,2,24.
    depths = [Q(5, 4), Q(5, 2), Q(5, 2), Q(9, 4)]
    finite = [4, 2, 2, 24]
    vertices = {}
    for a, b in product(range(1, 5), range(1, 3)):
        q = Q(a, b)
        steps = (1/q, q, q, 1/q)
        values = [u/r for u, r in zip(depths, steps)]
        if all(x >= 1 and (y*r) % math.lcm(*range(1, math.floor(x)+1)) == 0
               for x, y, r in zip(values, finite, steps)):
            vertices[q] = values
    assert set(vertices) == {1, 2}
    for d in (2, math.sqrt(2)):
        assert sum((a < d) != (b < d) for a, b in zip(vertices[1], vertices[2])) == 3
    unit = lambda x: x // (x & -x)
    assert [((unit(x)*unit(y)-1)//2) % 2 for x, y in [finite[:2], finite[2:]]] == [0, 1]
    signs = list(product([-1, 1], repeat=2))
    for split in (False, True):
        rows = [(1, 1) if t == 1 else (z, -z if split else z) for t, z in signs]
        for c, k in product(range(2), range(-6, 7)):
            close(sum(row[c]**k for row in rows)/4, .5 if k % 2 else 1.)
        close(sum(a*b for a, b in rows)/4, int(not split))
    odd = (2*8/81)*(6/math.pi**2/((3/4)*(8/9)))**2
    local = sum(1 for i in range(16) if i % 8 == 4)/16
    at_two = local*(1/4)**2*(1/16)*.5
    depth_volume = math.log(math.sqrt(2))**3*math.log(5/4)
    close(v.sector()["sector weight"], 2*odd*at_two*depth_volume/v.Z**4)
    close(v.sector()["sector contribution to global gap"]*1.e14, 5.1133730562, 1.e-10)
    print("Two-vertex orbit, three crossings, marginal channels and shared signs passed.")


def midpoint():
    # Finite candidate lists on both sides of the cut. Allow more vertices
    # than a particular window, then test actual matrix entries on subsets.
    d, eps = math.sqrt(2), 1.e-6
    ratios = sorted({Q(i, j) for i, j in product(range(1, 14), repeat=2)})
    for q in [Q(2), Q(5, 3), Q(11, 8), Q(7, 4), Q(13, 12)]:
        def signs(a, b):
            out, floors = {}, {}
            for r in ratios:
                e = (a*r, (d+eps)*q/r, b*q/r, (d+eps)*r)
                floors[r] = tuple(map(math.floor, e))
                if min(e) >= 1:
                    out[r] = math.prod(-1 if x < d else 1 for x in e)
            return out, floors

        plus, boxes = signs(d+eps, d+eps)
        assert all(s == 1 for s in plus.values())
        for a in (d+eps, d-eps, 1.1227, 2.458):
            first, f = signs(a, d+eps)
            second, g = signs(a, d-eps)
            assert f == g
            if abs(a-d) < 2*eps:
                assert f == boxes
            assert [r for r in first if first[r] != second[r]] == [q]
            if a == d+eps:
                assert [r for r in second if second[r] < 0] == [q]
            vertices = [Q(1), q] + [r for r in first if r not in (1, q)][::6]
            R = np.array([[0. if i == j else 1/max((i/j).numerator, (i/j).denominator)**2
                           for i in vertices] for j in vertices])
            for scale in (.01, .5, 1.):
                H = np.eye(len(vertices)) + scale*R/(2*max(R.sum(axis=0)))
                inv = np.linalg.inv(H)

                def coefficient(s):
                    return (H @ np.diag([s[r] for r in vertices]) @ inv)[0, 1]

                target = 2*H[0, 1]*inv[1, 1]
                close(abs(coefficient(first)-coefficient(second)), target)
                if a == d+eps:
                    close(coefficient(second), -target)
    print("Midpoint orbit stability and the matrix entries in Theorem 5A passed.")


def variance():
    rng = Random(53)
    for _ in range(150):
        p = np.array([rng.random() for _ in range(10)])
        p /= sum(p)
        r = np.arange(10) < rng.randrange(1, 10)
        phases = np.exp(2j*math.pi*np.array([[rng.random() for _ in range(6)] for _ in p]))
        V = 1-abs(phases @ phases.conj().T/6)**2
        w = np.outer(p, p)*V
        T = w[r[:, None] != r[None, :]].sum()
        assert min(p[r].sum(), p[~r].sum())*w.sum()-1e-14 <= T <= w.sum()+1e-14
    print("Two-class inequality passed for 150 nonuniform endpoint laws.")


def entropies():
    # Independent calculation using complex matrices, including a noncommuting pair.
    tr = lambda x: np.trace(x).real/len(x)

    def log(H):
        s, U = np.linalg.eigh(H)
        return (U*np.log(s)) @ U.conj().T

    def D(A, B):
        return tr(A @ (log(A)-log(B)))

    def cost(A, U):
        return D(U @ A @ U.conj().T, A)

    def average(xs):
        return sum(w*x for w, x in zip((.4, .6), xs))

    X = np.array([[0, .15, .02], [.15, 0, .13], [.02, .13, 0]])
    I = np.eye(3)
    b = .3
    S = np.diag([-1, 1, 1])
    Z = np.diag([1, 1j, -1])
    C = [X, Z @ X @ Z.conj().T]
    B = average(C)
    assert np.linalg.norm(X @ B-B @ X) > .001
    odd = lambda A: (A-S @ A @ S)/2
    k = average([tr(odd(x-B) @ odd(x-B)) for x in C])
    for l in (1., .25, .01):
        As, F = [I+l*x for x in C], I+l*B
        L = average([D(A, F) for A in As])
        M = l*l*average([tr((x-B) @ (x-B)) for x in C])
        assert M/(2*(1+b)) <= L <= M/(2*(1-b))
        gap = average([cost(A, S) for A in As])-cost(F, S)
        assert 0 < gap and abs(gap/(2*l*l)-k) <= l*b**3/(1-l*b)
        P = lambda A: (A+S @ A @ S)/2
        left = L-average([D(P(A), P(F)) for A in As])
        right = average([D(P(A), A) for A in As])-D(P(F), F)
        assert min(left, right) >= 0
        close(gap/2, left+right)
    # Exact sign average over the three vertices, integrated by Gaussian quadrature.
    steps, weights = np.polynomial.legendre.leggauss(12)
    integral = 0.
    for l, w in zip((1+steps)/2, weights/2):
        As, F = [I+l*x for x in C], I+l*B
        for signs in product([-1, 1], repeat=3):
            U = np.diag(signs)
            integral += w*(average([cost(A, U) for A in As])-cost(F, U))/(8*l)
    close(integral, average([D(I+x, I+B) for x in C]))
    print("Complex matrix checks of (3), (4), (8) and the strength integral passed.")


def residues():
    n = 4
    masks = [s for s in range(1 << n) if s.bit_count() <= 3]
    features = [sum(1 << i for i, s in enumerate(masks) if s & x == s) for x in range(1 << n)]
    for k in range(1, 9):
        for subset in combinations(features, k):
            parity = 0
            for f in subset:
                parity ^= f
            assert parity
    for n in range(33):
        data = v.residue_bound(n)
        assert data["residual bound in nats"] >= v.residue_bound(n, 512)["initial segment bound"]
    assert v.residue_bound(12)["residual bound in nats"] < 4.744e-9
    print("Degree-three averaging on all subsets of up to eight of 16 residues passed.")


def repeated():
    # Enumerate every observation and its two hypotheses with no binomial sums.
    for n in range(1, 10):
        words = list(product([-1, 1], repeat=n))
        for u in (1/16, 1/4):
            def p(word, z):
                return math.prod((1+z*u*x)/2 for x in word)
            law = {x: (p(x, 1)+p(x, -1))/2 for x in words}
            information = math.fsum(p(x, 1)*math.log(p(x, 1)/law[x]) for x in words)
            for m in range(n+1):
                rev = lambda x: tuple(-t for t in x[:m])+x[m:]
                cost = math.fsum(law[x]*math.log(law[x]/law[rev(x)]) for x in words)
                joint = math.fsum(p(x, 1)*math.log(p(x, 1)/p(rev(x), 1)) for x in words)
                c = v.trials(n, m, u)
                close(c["joint per trial"]*n, joint)
                close(c["reduced per trial"]*n, cost)
                close(c["information in one common sign"], information)
                close(c["reduced per trial"], v.trials(n, n-m, u)["reduced per trial"])
                assert 0 <= cost <= joint+1.e-12 and information <= math.log(2)
    close(v.trials()["reduced per trial"], .0376100539701)
    close(v.trials(64, 16)["reduced per trial"], .0263777, 5e-8)
    assert v.trials(1024, 256)["lost per trial"] < 1e-6
    assert v.trials(1024, 1024)["reduced per trial"] == 0
    print("Direct joint and reduced distributions through nine trials and rate examples passed.")


if __name__ == "__main__":
    volumes()
    example()
    midpoint()
    variance()
    entropies()
    residues()
    repeated()
