"""Exact coherent arithmetic readout. Verify all starts and the reduced clock."""
from pathlib import Path
import csv
import numpy as np
import sympy as sp
from rigidity import write
from centers import data

q, x = sp.symbols("q x")
signs = [1, -1, 1]


def eigenvalues(z, s, click_sign=1):
    """Return scaled density on W = +m, -m. In exact code pass SymPy expressions."""
    a, b = (2+s)/3, (1+2*s)/3
    c, d, e = [s+click_sign*(1-s)*j/3 for j in (1, 2, 3)]
    u, v = [], []
    for m, eps in enumerate(signs, 1):
        mean = 1+a*(m*m-3)*z+eps*b*m*z*z
        gap = c*m*z+eps*(d*(m*m-3)*z*z+e*z**3)
        u.append(mean+gap)
        v.append(mean-gap)
    return u, v


def projectors(W):
    for k in (-3, -2, -1, 1, 2, 3):
        P = sp.eye(W.rows)
        for j in (-3, -2, -1, 1, 2, 3):
            if j != k:
                P = P*(W-j*sp.eye(W.rows))/(k-j)
        assert P.trace() == [0, 5, 4, 1][abs(k)]
        yield k, P


def test_density():
    A, D, Z = data(3)
    n = len(A)
    pivot = np.outer(Z[0], Z[0])
    W = sp.Matrix(((pivot < 0) & (D == 1)).astype(int))
    F = sp.eye(n)[::-1, :]
    hits = (Z[1:] != Z[0]).astype(int)
    overlap = hits.T@hits
    assert np.array_equal(overlap, np.where(pivot == 1, 3-D, D))
    J = W**2-3*sp.eye(n)
    assert all(F*P == signs[abs(k)-1]*sp.sign(k)*P for k, P in projectors(W))
    rows = []
    for t in (1, -1):
        weight = overlap*(1 if t == 1 else pivot)
        M = sp.Matrix(n, n, lambda i,j: x**int(D[i,j])*(q+(1-q)*int(weight[i,j])/3))
        a, b = (2+q)/3, (1+2*q)/3
        c, d, e = [q+t*(1-q)*j/3 for j in (1, 2, 3)]
        L = sp.eye(n)+x*(a*J+c*W)+x*x*F*(b*W+d*J)+x**3*e*F
        assert (L-M).applyfunc(sp.expand).is_zero_matrix
        u, v = eigenvalues(x, q, t)
        for k, P in projectors(W):
            h = sp.factor((u if k > 0 else v)[abs(k)-1])
            assert (M*P-h*P).applyfunc(sp.expand).is_zero_matrix
            rows.append([t, k, P.trace(), str(h)])
    write('spectrum', 'click_sign W rank scaled_density', rows)
    print('Two signed readouts, twelve scaled spectral formulas verified on all twenty words.')


def pointer():
    path = Path(__file__).resolve().parents[1]/'silence'/'shifts.csv'
    L = []
    with path.open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            K = np.zeros((8,8), dtype=int)
            for j in range(8):
                c = row['start_'+str(j)]
                K[int(c[1:]), j] = 1 if c[0] == '+' else -1
            L.append(K)
    A, D, Z = data(3)
    I = np.eye(8, dtype=int)
    G = []
    for a in A:
        S = [(i in a) != (0 in a) for i in range(1,6)]
        K = sum(L[i] for i in range(5) if S[i])
        H = I+K
        assert np.array_equal(K@K, -3*I)
        assert np.array_equal(H.T@H, 4*I)
        assert np.array_equal(H@H@H, -8*I)
        G.append(H)
        for j in range(8):
            assert set(np.flatnonzero(H[:,j])) == {j}|{j^(k+1) for k in range(5) if S[k]}
    for t in (1, -1):
        V = np.stack([I+(B-I)*(1 if t == 1 else Z[0,i]) for i,B in enumerate(G)])
        for j in range(8):
            K = V[:,:,j]@V[:,:,j].T
            M = np.outer(Z[0], Z[0])
            assert np.array_equal(K, 1+np.where(M>0,3-D,t*D))
    print('Half-amplitude rotation, period six, 160 word-start tests and both pointer Gram matrices verified.')


if __name__ == '__main__':
    pointer()
    test_density()
