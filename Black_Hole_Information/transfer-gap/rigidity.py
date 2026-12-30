"""First-hit product constraints. Exact real or complex quiet Gram matrices."""
from itertools import combinations, product
from math import comb
import csv
import numpy as np
import sympy as sp

if not __debug__:
    raise SystemExit("Run without -O.")


def write(name, header, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf8') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)


def words(r):
    return [frozenset(u) for u in combinations(range(2*r), r)]


def partition(A, J):
    """Join words whose quiet vectors must coincide, conditional on active J."""
    parent = {a: a for a in A}
    def root(a):
        while a != parent[a]:
            a = parent[a]
        return a
    def join(a, b):
        parent[root(a)] = root(b)
    for j in range(1, 2*len(A[0])):
        D = [a for a in A if (j in a) != (0 in a)]
        for a in D:
            if j not in J:
                join(a, a ^ {0, j})
            else:
                join(a, next(b for b in D if (0 in b) == (0 in a)))
    return {frozenset(a for a in A if root(a) == t) for t in {root(w) for w in A}}


def labels(r):
    A = words(r)
    m = 2*r-1
    rows = []
    for size in range(m+1):
        for J in combinations(range(1, m+1), size):
            p = partition(A, J)
            if size in (1, m):
                j = 0 if size == m else J[0]
                assert p == {frozenset(a for a in A if (j in a) == t) for t in [0, 1]}
            else:
                assert len(p) == 1
            cyclic = {frozenset(frozenset((i+1)%(m+1) for i in a) for a in C) for C in p}
            assert (cyclic == p) == (len(p) == 1)
        rows.append([r, size, comb(m, size), len(p), size in (0, 1, m), cyclic == p and not size])
    return rows


def rectangle():
    q, a, b, c, d = sp.symbols('q a b c d', real=True)
    def kernel(x, y):
        return sp.Matrix([[1, x+sp.I*y], [x-sp.I*y, 1]])
    T = sp.kronecker_product(kernel(a, b), kernel(c, d))
    # T is the entrywise reciprocal of the normalized sum over histories.
    G = (sp.ones(4)-(1-q)*T)/q
    e = sp.Matrix([1, -1, -1, 1])
    assert sp.cancel((e.T*G*e)[0]+4*(1-q)/q*(a-1)*(c-1)) == 0
    print("Complex rectangle identity verified symbolically.")


def comparison():
    A = words(3)
    n = len(A)
    D = np.array([[len(a-b) for b in A] for a in A])
    X = np.arange(n)
    cycle = X[[A.index(frozenset((i+1)%6 for i in a)) for a in A]]
    R = .2**D/n
    rows = []
    for j in range(6):
        v = np.array([1 if j in a else -1 for a in A])
        C = (1+np.outer(v, v))/2
        T = C*R
        assert np.linalg.norm(R@T-T@R) < 1.e-13
        assert np.linalg.norm(T-T[cycle][:, cycle]) > .01
        assert np.linalg.eigvalsh(T)[-1] < np.linalg.eigvalsh(R)[-1]
        for k in range(1, 6):
            rest = [i for i in range(1, 6) if i != k]
            order = [A.index(frozenset(b+(i,))) for i in (0, k)
                     for b in combinations(rest, 2)]
            F = .75/(1-.25*C)
            S = (R*F)[order][:, order]
            S /= S.trace()
            M = S.reshape(2, 6, 2, 6)
            P, B = np.trace(M, axis1=1, axis2=3), np.trace(M, axis1=0, axis2=2)
            assert np.linalg.norm(S-np.kron(P, B)) < 1.e-13
        rows.append([j, *[f'{t:.10g}' for t in (np.linalg.eigvalsh(R)[-1],
                     np.linalg.eigvalsh(T)[-1], np.linalg.norm(T-T[cycle][:, cycle]))]])
    write('site', 'site top_before top_after cyclic_frobenius_error', rows)
    print('All six one-site leaks pass all five pair tests and fail cyclic invariance.')


if __name__ == '__main__':
    rectangle()
    data = labels(2)+labels(3)+labels(4)
    write('partitions', 'r active count components feasible feasible_with_cycle', data)
    print(sum(row[2] for row in data), 'active sets checked for four, six and eight records.')
    comparison()
