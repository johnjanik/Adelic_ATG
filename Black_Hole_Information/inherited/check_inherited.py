"""Reproducible finite checks for arithmetic inclusions and the exchange clock.

Only Python, NumPy and SciPy are needed unless --plot is requested.
The 4-bit partitions in the tables list their cells separated by a vertical bar.
"""
import argparse
import csv
from itertools import product
from math import cos, exp, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise SystemExit("Please run with Python assertions enabled.")

I = np.eye(2)
I4 = np.eye(4)
X = I[::-1]
P, Q = np.diag([1, 0]), np.diag([0, 1])
Z = P-Q
V = np.array([[0, 0], [1, 0]])
Y = 1j*(V-V.T)
signs = (-1, 1)
addresses = list(product(signs, repeat=2))
reverse = np.eye(4)[[0, 2, 1, 3]]
a = 0.4
c = 4/7
ap, dp = (1+c)/2, (1-c)/2
tol = 3e-10
residuals = {}


def check(name, lhs, rhs, atol=tol):
    err = float(np.max(np.abs(np.asarray(lhs)-rhs)))
    assert err < atol, (name, err, lhs, rhs)
    residuals[name] = max(residuals.get(name, 0), err)


def table(filename, headers, rows):
    with open(filename, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(headers.split())
        for row in rows:
            w.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x
                        for x in row])


def kron(*args):
    acc = args[0]
    for x in args[1:]:
        acc = np.kron(acc, x)
    return acc


def adj(U):
    return U.conj().T


def conj(U, A):
    return U @ A @ adj(U)


def comm(U, A):
    return U @ A - A @ U


def exchange(z):
    return kron(P, P)+kron(Q, Q)+z*kron(V, V.T)+np.conj(z)*kron(V.T, V)


XL, XR = kron(X, I), kron(I, X)
S = exchange(1)
B = (XL + XR)/2
C = kron(P, I)+kron(Q, X)
P00 = kron(P, P)
H = np.diag([sqrt(3), 2, sqrt(3)], 1)
H = H + H.T
K = expm(-a*H)
partition = np.trace(K)/4


def partitions(n):
    if n == 0:
        yield ()
        return
    for cells in partitions(n-1):
        yield cells + ((n-1,),)
        for i, cell in enumerate(cells):
            yield cells[:i] + (cell+(n-1,),) + cells[i+1:]


def name(cells):
    return "|".join("".join(map(str, x)) for x in cells)


def membership(cells):
    return np.array([[float(i in cell) for i in range(4)] for cell in cells])


parts = {name(p): p for p in partitions(4)}
masks = {k: membership(z).T @ membership(z) for k, z in parts.items()}
diag, middle, end = "0|1|2|3", "0|12|3", "03|1|2"
assert len(parts) == 15
links = list(zip(*np.tril_indices(4, -1)))


def check_clocks():
    counts = kron(Q, I)+kron(I, Q)
    theta = 2*pi/3
    rotations = [expm(-1j*k*theta*counts) for k in range(3)]
    units = np.eye(16).reshape(-1, 4, 4)
    for M in units:
        sym = (M+conj(S, M))/2
        twirl = sum(conj(R, M) for R in rotations)/3
        check("three rotation average", twirl, M*masks[middle])
        if np.array_equal(M, np.diag(M.diagonal())):
            check("symmetric count", comm(twirl, counts), 0)
            check("symmetric position", comm(sym, S), 0)
    check("Choi rank", np.linalg.matrix_rank(
        sum(np.outer(R.ravel(), R.ravel().conj()) for R in rotations)/3), 3)
    check("replica expectation", (XL+conj(S, XL))/2, B)
    # Commutants of all conjugate swaps, and of symmetric positions.
    syms = [(np.diag(x)+conj(S, np.diag(x)))/2 for x in I4]
    for ops, target in [([S], 10), (syms, 6), ([exchange(z) for z in (1, -1, 1j)], 5)]:
        test = np.stack([[comm(A, M).ravel() for M in units] for A in ops])
        assert 16-np.linalg.matrix_rank(test.transpose(0, 2, 1).reshape(-1, 16)) == target
    check("mixed clock distance", np.linalg.norm(B, "fro")/2, 1/sqrt(2))
    rows = []
    for j in range(301):
        time = j/5
        d = log(9/8)
        r = np.sinc(d*time/pi)
        # Independent quadrature on the finite interval.
        if j % 10 == 0:
            u, w = np.polynomial.legendre.leggauss(32)
            check("finite time coefficient", np.dot(w, np.cos(d*time*u))/2, r)
        assert 1-r <= (d*time)**2/6 + tol
        rows.append([time, 1, r, np.sinc(log(2)*time/pi)])
    table("synchrony.csv", "time equal_frequencies mixed_frequencies unwanted", rows)


def graph_types(cells):
    owner = {k: i for i, cell in enumerate(cells) for k in cell}
    neighbors = [set() for _ in cells]
    for i, (x, y) in enumerate(addresses):
        neighbors[owner[i]].add(owner[addresses.index((y, x))])
    seen = {}
    odd, bip = 0, 0
    for start in range(len(cells)):
        if start in seen:
            continue
        seen[start] = 1
        pending = [start]
        conflict = False
        while pending:
            i = pending.pop()
            for j in neighbors[i]:
                if j not in seen:
                    seen[j] = -seen[i]
                    pending.append(j)
                elif seen[j] == seen[i]:
                    conflict = True
        odd += int(conflict)
        bip += int(not conflict)
    return odd, bip


def intersections():
    # Find the common matrix functions independently of the graph criterion.
    gamma = kron(reverse, S, S)
    ident = np.eye(64)
    E2 = (ident + gamma)/2
    rows, records = [], {}
    for label, cells in parts.items():
        R = membership(cells)
        average = R.T @ np.diag(1/R.sum(axis=1)) @ R
        E1 = kron(average, np.eye(16))
        singular, vec = np.linalg.eigh(2*ident-E1-E2)
        common = vec[:, singular < 1e-9].T.reshape(-1, 4, 4, 4)
        odd, bip = graph_types(cells)
        assert len(common) == 10*odd+16*bip
        local_dims = [np.linalg.matrix_rank(common[:, i].reshape(len(common), 16),
                                            tol=1e-9) for i in range(4)]
        ordered = 16 in local_dims
        assert ordered == bool(bip)
        defect = np.linalg.norm(comm(E1, E2), ord=2)
        assert (defect < tol) == (np.max(abs(comm(average, reverse))) < tol)
        if label == "01|23":
            check("first address projection commutator", defect, 0.5)
        rows.append([label, odd, bip, len(common), int(ordered), int(defect < tol),
                     0 if defect < tol else defect])
        records[label] = (average, common, ordered)
    table("addresses.csv", "cells odd bipartite dimension ordered commuting defect", rows)
    return records
