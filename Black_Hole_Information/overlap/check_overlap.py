"""Finite matrix and exhaustive sign checks for the modular overlap study.

Use the working directory of the study. No assertions are optional.
Form the equilibrium path from its gated links before restricting any state.
"""
import argparse
import csv
from itertools import product
from math import cos, pi, sqrt

import numpy as np
from scipy.linalg import expm

I = np.eye(2)
I4 = np.eye(4)
X = I[::-1]
Z = np.diag([1, -1])
P, Q = (I + Z) / 2, (I - Z) / 2
V = np.array([[0, 0], [1, 0]])
Y = 1j * (V - V.T)
signs = (-1, 1)
a0 = 0.4
N, phi = 0.5, pi / 3
cf = 1 / (1 + 2 * N * (1 + N) * (1 - cos(phi)))
turn = np.array([[cf, -sqrt(1 - cf**2)], [sqrt(1 - cf**2), cf]])
H = np.diag([sqrt(3), 2, sqrt(3)], 1)
H = H + H.T
residuals = {}


def check(label, lhs, rhs, tol=2e-11):
    error = float(np.max(np.abs(np.asarray(lhs) - rhs)))
    residuals[label] = max(residuals.get(label, 0), error)
    if not error <= tol:
        raise AssertionError((label, error, lhs, rhs))


def table(path, columns, rows):
    with open(path, "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(columns.split())
        for row in rows:
            writer.writerow([f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                             for v in row])


def kron(*args):
    val = args[0]
    for part in args[1:]:
        val = np.kron(val, part)
    return val


def adj(M):
    return M.conj().T


def conj(U, M):
    return U @ M @ adj(U)


def comm(M, A):
    return M @ A - A @ M


def norm2(A):
    return np.vdot(A, A).real / len(A)


def hermitian_function(M, func):
    vals, cols = np.linalg.eigh(M)
    assert min(vals) > 0
    return (cols * func(vals)) @ adj(cols)


def exchange(b):
    return kron(P, P) + kron(Q, Q) + b * kron(V, V.T) + np.conj(b) * kron(V.T, V)


XL, XR = kron(X, I), kron(I, X)
C = kron(P, I) + kron(Q, X)
S = exchange(1)
B = (XL + XR) / 2
B8 = kron(I, B)
D0, D1 = kron(X, I4), kron(X, X, X)


def partial(M, dims, keep):
    """Trace away axes, keeping the other tensor factors in original order."""
    ds = list(dims)
    arr = M.reshape(ds + ds)
    for k in reversed(range(len(ds))):
        if k not in keep:
            arr = np.trace(arr, axis1=k, axis2=k + len(ds))
            ds.pop(k)
    n = int(np.prod(ds))
    return arr.reshape(n, n)


def clock(a):
    c, s = np.cosh(a), np.sinh(a)
    d, e = c * (c*c + 2*s*s), -s * (2*c*c + s*s)
    ell = e/d
    return c * np.cosh(2*a), d, ell, np.arctanh(ell)


def path(chi, b):
    """Order L, R, probe 1, probe 2. Finite rotation with equilibrium trace cf."""
    def contact(U):
        return kron((I4 + chi*XL)/2, I4) + kron((I4 - chi*XL)/2, U)
    g1 = contact(kron(turn, I)) @ kron(C, I4)
    g2 = kron(exchange(b), I4)
    g3 = kron(C @ exchange(b), I4) @ contact(kron(I, turn))
    J = np.zeros((64, 64), dtype=complex)
    for j, g in enumerate((g1, g2, g3), start=1):
        F = np.outer(I4[j], I4[j-1])
        link = H[j, j-1] * kron(F, g)
        J += link + adj(link)
    return J, g3 @ g2 @ g1


def check_path():
    states = {}
    for chi, b in product(signs, (*signs, 1j, np.exp(0.3j))):
        J, circuit = path(chi, b)
        check("path spectrum", np.linalg.eigvalsh(J), np.repeat([-3, -1, 1, 3], 16))
        check("circuit unitarity", adj(circuit) @ circuit, np.eye(16))
        # Include a Y tangent and a population imbalance in the input.
        for x in (-0.31, 0.25):
            rho = kron((I + x*X + 0.3*Y - 0.2*Z)/2, I/2, P, P)
            measured = np.trace(conj(circuit, rho) @ kron(I4, Q, Q))
            check("coherent joint readout", measured, (1-cf**2)**2*(1+x*np.real(b))/4)
        for a in (0, -0.25, a0, 1.0):
            K = expm(-a*H)
            z, d, ell, kappa = clock(a)
            raw = expm(-a*J)
            check("partition", np.trace(raw)/64, z)
            h = raw / np.trace(raw)
            if a == a0 and b in signs:
                states[chi, b] = h
            check("clock discarded", partial(h, (4, 16), [1]), np.eye(16)/16)
            ct = partial(h, (4, 16), [0])
            check("clock diagonal", np.diag(ct), np.diag(K)/(4*z))
            cf_term = (1+cf+(1-cf)*chi*b)/2
            check("last link", ct[3, 2], -sqrt(3)*np.sinh(a)*np.cosh(a)**2*cf_term/(16*z))
            mid = partial(h, (4, 4, 4), [0, 1])[4:12, 4:12]
            check("stage mass", np.trace(mid), d/(2*z))
            reg = mid*8/np.trace(mid)
            check("middle density", reg, np.eye(8) + ell*kron(X, exchange(b)))
            t = 0.71
            A = hermitian_function(reg, lambda x: x**(1j*t))
            diff = conj(A, B8) - B8
            predicted = np.sin(kappa*t)**2 * (1-np.real(b))
            check("address discrepancy", norm2(diff), predicted)
            check("perturbed norm", np.trace(reg @ adj(diff) @ diff)/8, predicted)
            check("full unitary", conj(expm(-1j*a*t*J), kron(I4, B, I4)),
                  conj(hermitian_function(h, lambda x: x**(1j*t)), kron(I4, B, I4)))
    return states


def check_records(states):
    rows = []
    dims = (4, 2, 2, 4)
    ref = None
    # Two fair digits. Construct the full states before forgetting either one.
    laws = {"aligned": lambda x, y: 1, "second_digit": lambda x, y: y,
            "reversed": lambda x, y: -1, "whole_twist": lambda x, y: x}
    for x, y in product(signs, repeat=2):
        D = kron(I4, np.diag([1, y]), I, I4)
        check("hidden automorphism", conj(D, states[x*y, 1]), states[x, y])
    for name, law in laws.items():
        branches = [(x, law(x, y)) for x, y in product(signs, repeat=2)]
        v, w = sum(b for _, b in branches)/4, sum(x*b for x, b in branches)/4
        h = sum(states[x, b] for x, b in branches)/4
        diagonal = sum(conj(kron(I4, p, I, I4), h) for p in (P, Q))
        if ref is None:
            ref = diagonal
        dist = np.linalg.norm(diagonal-ref, "fro")
        if w == 0:
            check("all L-diagonal data", diagonal, ref)
        else:
            assert dist > 0.01
        ct = partial(h, dims, [0])[2:, 2:]
        vals = np.linalg.eigvalsh(ct/np.trace(ct))
        gap = vals[1]-vals[0]
        K = expm(-a0*H)
        predicted = np.hypot(K[2, 2]-K[3, 3], K[3, 2]*(1+cf+(1-cf)*w)/4)
        check("clock spectral gap", gap, predicted/(K[2, 2]+K[3, 3]))
        mid = partial(h, dims, [0, 1, 2])[4:12, 4:12]
        witness = np.trace(mid @ D1)/np.trace(mid @ D0)
        check("unconditioned witness", witness, v)
        rows.append([name, v, w, gap, np.log(vals[1]/vals[0]), witness.real or 0.0, dist])
    table("routes.csv", "law v w0 clock_gap frequency witness diagonal_frobenius", rows)
