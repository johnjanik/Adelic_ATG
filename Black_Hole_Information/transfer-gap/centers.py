"""Invariance of the two original pivot centers. No relabeling assumption."""
from math import comb, sqrt
from itertools import combinations
import sympy as sp
import numpy as np
from rigidity import words, write


def data(r):
    A = words(r)
    D = np.array([[len(a-b) for b in A] for a in A])
    bits = np.array([[1 if j in a else -1 for a in A] for j in range(2*r)])
    return A, D, bits


def f(r, x):
    return sum(comb(r, k)**2*x**k for k in range(r+1))


def cross(r, x):
    return sum(comb(r-2, d-1)*comb(r, d)*x**d for d in range(1, r))


def check(r):
    A, D, bits = data(r)
    n = len(A)
    x = sp.Symbol('x')
    # The top eigenspace of W_h^2 is constant on each pivot tile.
    for z in bits:
        P = (1+np.outer(z, z))/n
        W = ((D == 1) & (z[:, None] != z[None, :])).astype(int)
        assert np.linalg.matrix_rank(r*r*np.eye(n)-W@W) == n-2
        assert np.allclose(W@W@P, r*r*P)
    a, b = comb(2*r-2, r-2), comb(2*r-2, r-1)
    for i, j in combinations(range(2*r), 2):
        tile = np.flatnonzero(bits[j] == 1)
        I = tile[bits[i, tile] > 0]
        J = tile[bits[i, tile] < 0]
        assert (len(I), len(J)) == (a, b)
        U = D[I][:, J]
        for d in range(1, r):
            h = int(cross(r, x).coeff(x, d))
            assert np.all((U == d).sum(axis=1) == h)
            assert np.all((U == d).sum(axis=0)*b == a*h)
    print('r =', r, 'pivot-tile cross sum times n:', cross(r, x))
    return a, b


def tests(r, rows):
    a, b = check(r)
    A, D, bits = data(r)
    n = len(A)
    z = bits[0]
    P, Q = [(1+np.outer(t, t))/n for t in bits[:2]]
    for x in (.001, .2, .7):
        R = x**D/n
        m, v = f(r, x)/n, (1-x)*f(r-1, x)/n
        scale = sqrt(a*b)/(a+b)*cross(r, x)/(r*n)
        for c in (0., .5, -.5, 1j, .4+.3j, 1.):
            G = np.where(z[:, None] == z[None, :], 1.,
                         np.where(z[:, None] == 1, c, np.conj(c)))
            S = R*G
            peak = np.linalg.eigvalsh(S)[-1]
            assert abs(m-peak-(1-abs(c))*(m-v)/2) < 1.e-13
            eta = np.linalg.norm(S@Q-Q@S, ord=2)
            assert np.linalg.norm(S@P-P@S) < 1.e-13
            assert eta >= scale*(1-np.real(c))-1.e-13
            assert (eta < 1.e-12) == (c == 1)
            rows.append([r, x, c, *[f'{t:.12g}' for t in
                          (m, peak, eta, scale*(1-np.real(c)))]])
    for i, j in combinations(range(2*r), 2):
        # Product dephasing preserves both centers and loses the spectral edge.
        R = .2**D/n
        S = .1**D/n
        assert np.linalg.eigvalsh(S)[-1] < np.linalg.eigvalsh(R)[-1]
        for z in bits[[i, j]]:
            P = (1+np.outer(z,z))/n
            assert np.linalg.norm(S@P-P@S) < 1.e-13


if __name__ == '__main__':
    rows = []
    for r in (2, 3, 4):
        tests(r, rows)
    write('overlap', 'r x overlap peak_before peak_after commutator lower_bound', rows)
    print(len(rows), 'complex Gram, spectral and second-center tests passed.')
