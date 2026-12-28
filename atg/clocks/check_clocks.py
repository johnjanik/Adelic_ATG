#!/usr/bin/env python3
"""Numerical and discrete tests for Adelic ATG Note 52. Standard library only."""
import cmath
from fractions import Fraction
from itertools import product
import math
import random
import sys

sys.dont_write_bytecode = True
import clocks as c


def near(actual, expected, tolerance=2e-12):
    assert abs(actual-expected) <= tolerance, (actual, expected)


def signs():
    # Both pointer tables have the same action on each one-record graph.
    for k in range(-10, 11):
        sign = list(product((-1, 1), repeat=2))
        for common in (False, True):
            table = [(1, 1) if x == 1 else (z, z if common else -z) for x, z in sign]
            for d in (0, 1):
                mean = sum(pair[d]**k for pair in table)/4
                assert mean == (1 if k % 2 == 0 else .5)
            opposite = sum((x/y)**k for x, y in table)/4
            assert opposite == (1 if common or k % 2 == 0 else 0)
    for v in product(range(-2, 3), repeat=3):
        marks = v+(-sum(v),)
        for classes in product((0, 1), repeat=4):
            word = math.prod((-1)**(a*b) for a, b in zip(marks, classes))
            for x, z in product((-1, 1), repeat=2):
                phases = (1, 1) if x == 1 else (z, -z)
                actual = math.prod(phases[b]**a for a, b in zip(marks, classes))
                assert actual == (word if x == -1 else 1)
    for k in range(1, 513):
        bit = k & -k
        for j in range(512):
            assert ((j+k) & bit) != (j & bit)
    print("Sign controls, equal marginals, neutral character products and detecting bits passed.")


def two_levels():
    for delta, g in product((.125, .25, .375, .4375), (0, .25, .5, .75, 1)):
        u, v = delta**2, g*delta**2
        for time in (-2, 0, .2, 1, 4, 8):
            data = c.block(delta, g, time)
            for w, key in ((u, "joint flip"), (v, "reduced flip")):
                off = ((1+w)**(1j*time)-(1-w)**(1j*time))/2
                near(data[key], abs(off)**2)
                corr = sum((1+s*w)*((1-s*w)/(1+s*w))**(1j*time)
                           for s in (-1, 1))/2
                near(corr.real, 1-2*data[key])
                near(corr.imag, -w*math.sin(2*time*math.atanh(w)))
        for degrees in (0, 30, 90, 135, 180):
            data = c.reading(delta, g, degrees)
            z = cmath.exp(1j*math.radians(degrees))
            # In the eigenbasis, L has diagonal (1+z)/2 and off-diagonal (1-z)/2.
            def spectral(w, t):
                h = (1-w, 1+w)
                return sum(h[j]*abs((1+(1 if i == j else -1)*z)/2)**2
                           * (h[i]/h[j])**(1j*t) for i, j in product(range(2), repeat=2))/2
            near(spectral(u, 0), 1)
            near(spectral(u, -1j), 1)
            near(spectral(v, -.5j)-spectral(u, -.5j), data["midpoint gap"])
            eps = 1e-5
            near((spectral(v, eps)-spectral(u, eps)).imag/eps,
                 data["entropy response gap in nats"], 2e-11)
            r = c.midpoint_integral(delta, g, degrees, 10, 2048)
            assert r["absolute error"] < r["tail bound only"]+1e-13
        d = c.block(delta, g)
        m, loss = d["M"], d["loss in nats"]
        assert m/(2*(1+u))-1e-14 <= loss <= m/(2*(1-u))+1e-14
    near(c.block()["joint flip"], .003911342889427408)
    print("Block probabilities, entropy, modular strip and 100 midpoint integrals passed.")


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def product_matrix(x, y):
    columns = list(zip(*y))
    return [[sum(a*b for a, b in zip(row, col)) for col in columns] for row in x]


def difference(x, y):
    return matrix(len(x), lambda i, j: x[i][j]-y[i][j])


def modular_unitary(x):
    """Convergent Taylor series for (I + X)^i on the tested norm interval."""
    n = len(x)
    out = matrix(n, lambda i, j: complex(i == j))
    term = out
    for k in range(1, 65):
        factor = (1j+1-k)/k
        term = [[v*factor for v in row] for row in product_matrix(term, x)]
        out = matrix(n, lambda i, j: out[i][j]+term[i][j])
    adj = matrix(n, lambda i, j: out[j][i].conjugate())
    gram = product_matrix(out, adj)
    for i, j in product(range(n), repeat=2):
        near(gram[i][j], int(i == j))
    return out


def norm2(x, cells):
    n = len(x)
    return sum(abs(x[i][j])**2 for i, j in product(range(n), repeat=2)
               if cells[i] == cells[j])/n


def matrix_tests():
    rng = random.Random(528)
    count = 0
    for n in (2, 3, 5, 8):
        for chain, b in ((True, .125), (True, .49), (False, .125), (False, .055)):
            # X on a chain, or many allowed edges without a common parity.
            x = matrix(n, lambda i, j: 0. if i == j else
                       (float(abs(i-j) == 1) if chain else 1/(i-j)**2))
            scale = b/max(map(sum, x))
            x = matrix(n, lambda i, j: x[i][j]*scale)
            base = modular_unitary(x)
            if chain:
                # Independent sine transform of the path adjacency matrix.
                pi = math.pi
                vectors = [[math.sqrt(2/(n+1))*math.sin((j+1)*k*pi/(n+1))
                            for j in range(n)] for k in range(1, n+1)]
                lam = [1+2*scale*math.cos(k*pi/(n+1)) for k in range(1, n+1)]
                for i, j in product(range(n), repeat=2):
                    near(base[i][j], sum(val**1j*v[i]*v[j] for val, v in zip(lam, vectors)))
            for _ in range(6):
                p = rng.uniform(.05, .95)
                z = [cmath.exp(1j*rng.uniform(-math.pi, math.pi)) for _ in range(n)]
                other = matrix(n, lambda i, j: z[i]*x[i][j]*z[j].conjugate())
                y = matrix(n, lambda i, j: p*x[i][j]+(1-p)*other[i][j])
                reduced = modular_unitary(y)
                w = difference(x, other)
                def hidden(cells):
                    return p*(1-p)*norm2(w, cells)

                def gap(cells):
                    return norm2(reduced, cells)-norm2(base, cells)

                m = hidden([0]*n)
                if chain:
                    parity = [j % 2 for j in range(n)]
                    assert math.cos(math.log(3))*m-1e-13 <= gap(parity)
                    assert gap(parity) <= (1+b)*m/(1-b*b)**2 + 1e-13
                if b <= .125:
                    assert .4*m-1e-13 <= gap(range(n)) <= 1.6*m+1e-13
                    for k in range(1, n+1):
                        cells = [j//k for j in range(n)]
                        assert .1*m-2*hidden(cells)-1e-13 <= gap(cells) <= 2*m+1e-13
                count += 1
    print(f"{count} matrix trials passed, including complex phases and coarse intervals.")


def resolution():
    for a in (2, 3, 11, 24, 101, 128):
        for width in (.1, .02, .05, .5):
            grid = c.grid(Fraction(a, a-1), width)
            s = math.log(a/(a-1))
            n = 10000
            separated = sum(math.floor((j+.5)/n+s/width) > 0 for j in range(n))/n
            near(separated, grid["chance of separation"], 1/n)
    mult = 1
    weights = [0.]
    for k in range(1, 401):
        mult = math.lcm(mult, k)
        weights.append(math.log1p(1/k)/mult)
    for n in range(2, 81):
        bound = c.precision(8, n)
        assert sum(weights[n:])/sum(weights) <= 16*bound["tail contribution bound"]
    for k in range(1, 33):
        s = sum((a-1)/(128*a**12) for a in range(k+1, 4097))
        assert s <= c.precision(k, 20)["small-shift bound"]
    bounds = c.constants()
    assert bounds["limiting relative error bound"] < .544
    assert bounds["finite lower coefficient"] > .12
    assert bounds["finite upper coefficient"] < 1.786
    print("Random grid offsets, window tails, coefficient sums and return estimates passed.")


if __name__ == "__main__":
    signs()
    two_levels()
    matrix_tests()
    resolution()
