"""Exact compact magic square from the arithmetic detector via triality.

Use the symmetric product x*y = conjugate(x) conjugate(y), and the
triality convention D_0(x*y)=D_1(x)*y+x*D_2(y). No precomputed Lie tables.
"""
from itertools import combinations, product
from math import comb
import numpy as np
import sympy as sp
from frame import L, names, units, integral, write, axis


def vec(t):
    return sp.Matrix(t.reshape(-1, 1))


class Trial:
    def __init__(self, subset):
        self.n = n = len(subset)
        e = np.eye(n, dtype=int)
        # P[i,j,k] is coefficient k of e_i * e_j.
        c = np.array([1]+[-1]*(n-1))
        P = L[np.ix_(subset, subset, subset)].transpose(0, 2, 1)
        P = P*c[:, None, None]*c[None, :, None]
        assert np.array_equal(P, P.transpose(1, 2, 0))
        self.table = [[axis(z) for z in row] for row in P]
        left, right = P.transpose(0, 2, 1), P.transpose(1, 2, 0)
        # Obtain the whole triality algebra as the skew kernel.
        def relation(T):
            return (np.einsum('ijz,kz->ijk', P, T[0]) -
                    np.einsum('zjk,zi->ijk', P, T[1]) -
                    np.einsum('izk,zj->ijk', P, T[2]))
        self.eq = relation
        trial = []
        for h in range(3):
            for i, j in combinations(range(n), 2):
                D = np.zeros((3, n, n), dtype=int)
                D[h, j, i], D[h, i, j] = 1, -1
                trial.append(D)
        if not trial:
            self.dim = 0
            self.base = []
            self.pairs, self.br = {}, {}
            return
        H = sp.Matrix.hstack(*[vec(relation(d)) for d in trial])
        self.base = []
        for a in H.nullspace():
            T = sum(int(k)*d for k, d in zip(a*sp.ilcm(*[v.q for v in a]), trial))
            assert not relation(T).any() and T.any()
            self.base.append(T)
        self.dim = len(self.base)
        F = sp.Matrix.hstack(*[vec(d) for d in self.base])
        rows = list(F.T.rref()[1])
        inv = F[rows, :].inv()
        den = sp.ilcm(*[v.q for v in inv])
        num = integral(inv*den)

        def coefficient(T):
            v = num@T.flatten()[rows]
            assert not (v % den).any()
            q = v//den
            assert np.array_equal(T, np.einsum('a,aijk->ijk', q, self.base))
            return [(i, int(a)) for i, a in enumerate(q) if a]
        self.br = {(i, j): coefficient(X@Y-Y@X)
                   for (i, X), (j, Y) in combinations(enumerate(self.base), 2)}
        self.pairs = {}
        for a, b in product(range(n), repeat=2):
            if a == b:
                continue
            S = np.outer(e[b], e[a])-np.outer(e[a], e[b])
            T = np.stack((4*S, right[b]@left[a]-right[a]@left[b],
                          left[b]@right[a]-left[a]@right[b]))
            assert not relation(T).any()
            for i in range(3):
                self.pairs[i, a, b] = coefficient(np.roll(T, i, axis=0))


def square(A, B):
    a, b, m = A.n, B.n, A.dim+B.dim
    N = m+3*a*b
    C = [[[] for _ in range(N)] for _ in range(N)]
    def put(i, j, v):
        assert i != j and not C[i][j]
        C[i][j] = list(v)
        C[j][i] = [(k, -c) for k, c in C[i][j]]
    def f(h, x, y):
        return m+(h*a+x)*b+y

    for first, offset, X in ((True, 0, A), (False, A.dim, B)):
        for (i, j), values in X.br.items():
            put(offset+i, offset+j, [(offset+k, c) for k, c in values])
        for d, D in enumerate(X.base):
            for h, x, y in product(range(3), range(a), range(b)):
                u = x if first else y
                S = [(f(h, k, y) if first else f(h, x, k), int(v))
                     for k, v in enumerate(D[h, :, u]) if v]
                put(offset+d, f(h, x, y), S)
    for h in range(3):
        for x, y, z, w in product(range(a), range(b), range(a), range(b)):
            k, t = A.table[x][z]
            l, u = B.table[y][w]
            put(f(h, x, y), f((h+1)%3, z, w), [(f((h+2)%3, k, l), t*u)])
            if y == w and x < z:
                put(f(h, x, y), f(h, z, w), A.pairs[h, x, z])
            if x == z and y < w:
                put(f(h, x, y), f(h, z, w),
                    [(A.dim+i, c) for i, c in B.pairs[h, y, w]])
    return C


def certify(C):
    N = len(C)
    # All distinct triples, with alternation accounting for repetitions.
    for i, j, k in combinations(range(N), 3):
        result = {}
        for x, y, z in ((i, j, k), (j, k, i), (k, i, j)):
            for l, a in C[x][y]:
                for t, b in C[l][z]:
                    result[t] = result.get(t, 0)+a*b
        assert not any(result.values()), (i, j, k, result)
    # Compute -Tr(ad_i ad_j) from sparse entries indexed by (column,row).
    adj = {}
    for i, row in enumerate(C):
        for j, items in enumerate(row):
            for k, value in items:
                adj.setdefault((j, k), []).append((i, value))
    K = sp.zeros(N)
    for (j, k), data in adj.items():
        for i, a in data:
            for l, b in adj.get((k, j), []):
                K[i, l] -= a*b
    assert K == K.T
    for part in K.connected_components():
        H = K[part, part]
        U, D = H.LDLdecomposition(hermitian=False)
        assert U*D*U.T == H and all(t > 0 for t in D.diagonal())
    return [N, sum(bool(C[i][j]) for i, j in combinations(range(N), 2)),
            comb(N, 3), N]


def main():
    algebras = list(map(Trial, units))
    assert [T.dim for T in algebras] == [0, 2, 9, 28]
    print('Triality dimensions', [T.dim for T in algebras], flush=True)
    rows = []
    for (i, A), (j, B) in product(enumerate(algebras), repeat=2):
        data = certify(square(A, B))
        rows.append([names[i], names[j], A.dim, B.dim, 3*A.n*B.n, *data])
        print(names[i]+names[j], 'dimension', data[0], 'Jacobi triples', data[2], flush=True)
    write('square', 'left right tri_left tri_right tensor_part dimension nonzero_brackets jacobi negative_killing', rows)
    print(sum(row[-2] for row in rows), 'Jacobi identities and 16 negative definite Killing forms verified.')


if __name__ == '__main__':
    main()
