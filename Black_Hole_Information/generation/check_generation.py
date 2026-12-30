"""Finite checks for the arithmetic generation study. Run with assertions."""
import argparse
import csv
from itertools import combinations, permutations, product
from math import comb, pi, sqrt

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.linalg import block_diag, expm

if not __debug__:
    raise SystemExit("Run without -O. Assertions supply the checks.")

errors = {}


def check(name, x, y, tol=2e-11):
    err = float(np.max(np.abs(np.asarray(x)-y)))
    assert err < tol, (name, err)
    errors[name] = max(errors.get(name, 0.), err)


def save(name, headings, rows):
    with open(name+".csv", "w", newline="", encoding="utf8") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(headings.split())
        w.writerows([[f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                      for v in row] for row in rows])


def kron(*factors):
    out = factors[0]
    for y in factors[1:]:
        out = np.kron(out, y)
    return out


def hermitian_log(M):
    d, U = np.linalg.eigh(M)
    assert min(d) > 0
    return (U*np.log(d)) @ U.conj().T


def hopping(a, b):
    L = np.diag([a, b, a], 1)
    return L+L.T


X = np.fliplr(np.eye(2))
Z = np.diag([1., -1.])
I = np.eye(2)
path = hopping(sqrt(3), 2)
mirror = np.fliplr(np.eye(4))
hypercube = sum(kron(*[X if j == i else I for j in range(3)]) for i in range(3))
isom = np.zeros((8, 4))
for i in range(8):
    w = i.bit_count()
    isom[i, w] = 1/sqrt(comb(3, w))


def paired():
    check("symmetric cube isometry", isom.T @ isom, np.eye(4))
    check("symmetric cube path", hypercube @ isom, isom @ path)
    check("centered spectrum", np.linalg.eigvalsh(path), [-3, -1, 1, 3])
    # Reflected marks keep all four T words diagonal for every working coherence.
    rows = []
    for x in (.001, .05, .2, .5, .8):
        b = np.arctanh(x)
        D = (I+x*X)/2
        G = kron(D, D, D)
        log = hermitian_log(G)
        check("pairwise logarithm", log+np.eye(8)*np.log(8*np.cosh(b)**3), b*hypercube)
        check("compressed logarithm", isom.T @ log @ isom, hermitian_log(isom.T @ G @ isom))
        for angle in (.23, 1.4, -2.61):
            z = np.exp(1j*angle)*np.sqrt(2*x)
            A = np.array([[1, z], [z.conjugate(), 2]])
            R = kron(A, A)
            O = R[1:3, 1:3]
            check("neutral compression", O/np.trace(O), D)
            assert abs(R[0, 1]) > .0001
            mixed = kron(R, np.diag([1, 1.7]), np.diag([1, 1.7]))
            ids = [int(w, 2) for w in ("0011", "0110", "1001", "1100")]
            T = mixed[np.ix_(ids, ids)]
            check("reflected clock diagonal", T, np.diag(np.diag(T)))
        for t in (pi/12, pi/4, pi/2):
            U = expm(-1j*t*log/b)
            check("modular transfer", abs(U[7, 0])**2, np.sin(t)**6)
        # Matrix units of the cyclic block. Log modular frequencies on its GNS space.
        weights = np.linalg.eigvalsh(isom.T @ log @ isom)/b
        check("right column with energy -1", weights-weights[1], [-2, 0, 2, 4])
        assert set(np.rint(np.subtract.outer(weights, weights)).astype(int).flat) == set(range(-6, 7, 2))
        rows.append([x, b, pi/(2*b), -3*np.log(np.cosh(b))/b, 1-(-3*np.log(np.cosh(b))/b)])
    save("paired", "x beta first_time scalar_relative_to_trace_in_beta_units shift_to_plus_one", rows)


def matching():
    # A permutation matches occupied endpoints {0,1,2} to {3,4,5}.
    ports = list(permutations(range(3)))
    def odd_space(p):
        return {w for w in product((0, 1), repeat=6) if all(
            w[i] != w[3+p[i]] for i in range(3))}
    subspaces = [odd_space(p) for p in ports]
    assert all(len(s) == 8 for s in subspaces)
    assert len(set.intersection(*subspaces)) == 2 and len(set.union(*subspaces)) == 20
    counts = {2: 0, 4: 0}
    for a, b in combinations(subspaces, 2):
        counts[len(a & b)] += 1
    assert counts == {2: 6, 4: 9}

    def match(left, right, reverse):
        out = [None]*3
        order = np.argsort(right)
        for j, k in zip(np.argsort(left), order[::-1] if reverse else order):
            out[j] = int(k)
        return tuple(out)
    for reverse in (True, False):
        for a, b in product(ports, repeat=2):
            p = match(a, b, reverse)
            assert all(a[i] == (2-b[p[i]] if reverse else b[p[i]]) for i in range(3))
            q = match(b, a, reverse)
            assert all(q[p[j]] == j for j in range(3))
    rows = []
    for k in (2, 3, 4, 8, 12, 16, 20):
        n = 2**k
        p = ((n-1)*(n-2)/n**2)**2
        assert 1-p <= 6/n
        rows.append([k, n, p, 1-p])
    save("matching", "bits_after_leading_one buckets no_ties rejected", rows)
