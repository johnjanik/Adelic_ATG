"""Construct the three logical pairs inside a completed real detector frame."""
from itertools import combinations, product
from math import prod
import numpy as np
import sympy as sp
from frame import I, L, write
from square import Trial

J = [L[k]@L[k+1] for k in (2, 4, 6)]
X = [-1j*M for M in J]
Z = []
Y = []
prefix = I
for i, x in enumerate(X):
    Z.append(-1j*prefix@L[2+2*i])
    Y.append(-1j*prefix@L[3+2*i])
    prefix = prefix@x
parity = int((prefix@(1j*L[1])).trace().real/8)


def same(A, B):
    assert np.array_equal(A, B)


def pauli():
    for xs in (X, Y, Z):
        for v in xs:
            same(v, v.conj().T)
            same(v@v, I)
    for i in range(3):
        same(Z[i]@Y[i], -1j*X[i])
        same(X[i]@Z[i], -1j*Y[i])
        same(Y[i]@X[i], -1j*Z[i])
        for j in range(i):
            for a, b in product([X[i], Y[i], Z[i]], [X[j], Y[j], Z[j]]):
                same(a@b, b@a)
    same(prefix, parity*1j*L[1])
    for M in J:
        same(abs(M), abs(L[1]))
    for bits in product([1, -1], repeat=3):
        for axis in X, Z:
            P = I
            for v, mu in zip(axis, bits):
                P = P@(I+mu*v)/2
            same(P@P, P)
            assert np.trace(P) == 1
    print('Three full commuting Pauli factors. Product of X equals', parity, 'times i L_1.')


def intertwine():
    # Left multiplication satisfies A(xy)=(B x)y+x(C y).
    # Undo both conjugations before using the para-product triality checker.
    O = Trial(list(range(8)))
    conj = np.diag([1]+[-1]*7)
    rows = []
    for i, M in enumerate(J):
        B = I*0
        a = 2+2*i
        B[a+1, a], B[a, a+1] = 2, -2
        for j, N in enumerate(L):
            same(M@N-N@M, np.einsum('j,jab->ab', B[:, j], L))
        same(O.eq([M, conj@B@conj, conj@M@conj]), np.zeros((8, 8, 8), int))
        for k in range(8):
            rows.append([i+1, k, *M[:, k], *B[:, k]])
    # Projection to output skew matrices is onto and one-to-one.
    assert sp.Matrix(np.stack(O.base)[:, 0].reshape(28, 64)).rank() == 28
    write('clocks', 'pair column '+' '.join('amplitude_'+str(i) for i in range(8))+
          ' '+' '.join('operator_'+str(i) for i in range(8)), rows)
    print('Triality intertwining holds coefficient by coefficient. First projection has rank 28.')


def test_weights():
    rows = []
    for b in ((1, 1, 1), (1, 1, 2), (1, 2, 3), (2, 4, 5), (3, 4, 8)):
        A = sum(v*M for v, M in zip(b, J))
        D = sum(v*(2*(np.outer(I[k+1], I[k])-np.outer(I[k], I[k+1])))
                for v, k in zip(b, (2, 4, 6)))
        S = sorted(sum(c*d for c, d in zip(s, b)) for s in product((1, -1), repeat=3))
        T = sorted([0, 0]+[a for v in b for a in (-2*v, 2*v)])
        for M, w in ((A, S), (D, T)):
            f = sp.Matrix(M).charpoly()
            assert f.as_expr().expand() == prod(f.gen-sp.I*v for v in w).expand()
        assert (S == T) == (sum(b) == 2*max(b))
        rows.append([*b, *S, *T, S == T])
    write('weights', 'beta1 beta2 beta3 '+' '.join('spin_'+str(i) for i in range(8))+
          ' '+' '.join('vector_'+str(i) for i in range(8))+' same', rows)
    print('Characteristic polynomials verified. Unit rates give two distinct spectra.')


if __name__ == '__main__':
    pauli()
    intertwine()
    test_weights()
