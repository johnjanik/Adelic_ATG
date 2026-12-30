"""Verify the two-use pointer conjugation from the seven signed shift rows."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import csv
import numpy as np
from rigidity import write


def shifts():
    L = [np.eye(8, dtype=int)]
    with (Path(__file__).resolve().parents[1]/'silence'/'shifts.csv').open() as f:
        for row in csv.DictReader(f):
            P = np.zeros((8, 8), dtype=int)
            for j in range(8):
                k = row['start_'+str(j)]
                P[int(k[1:]), j] = 1 if k[0] == '+' else -1
            L.append(P)
    return np.stack(L)


def check():
    L = shifts()
    I = L[0]
    # 17 samples determine the cleared degree <= 16 polynomial. Small integers
    # keep matrix products in int64. Accumulate squared norms in Python ints.
    samples = [Fraction(i, j) for j in range(1, 5) for i in range(-4, 5)
               if Fraction(i, j).denominator == j]
    assert len(set(samples)) >= 17
    rows = []
    for origin in range(8):
        # The product on the original coordinates uses left multiplication
        # by L_i e_origin = +/- e_k with matrix L_i.
        M = np.einsum('ik,ijl->kjl', L[:, :, origin], L)
        mult = M.transpose(1, 0, 2).reshape(8, 64)
        J = 2*I[:, [origin]]@I[[origin], :]-I
        assert (M[origin] == I).all() and (M[:, :, origin] == I).all()
        for T in combinations(range(1, 6), 3):
            K = L[list(T)].sum(axis=0)
            for t in samples:
                i, j = t.numerator, t.denominator
                a, b, d = j*j-3*i*i, 2*i*j, j*j+3*i*i
                U = a*I+b*K
                assert (U.T@U == d*d*I).all() and d <= 64
                C = U@J@U@J
                assert (C[:, origin] == d*d*I[:, origin]).all()
                p = U[:, origin]
                assert (np.einsum('i,ijk->jk', p, M) == U).all()
                right = np.einsum('ijk,k->ji', M, J@p)
                assert (C == U@right).all()
                defect = d*d*C@mult-mult@np.kron(C, C)
                hs = sum(int(z)**2 for z in defect.flat)
                expected = 96*(d*d-a*a)*(4*a*a-d*d)**2*d**2
                assert hs == expected
                if b and 4*a*a == d*d:
                    assert (C@C@C == d**6*I).all() and not (C == d*d*I).all()
                    assert (U@U@U == -np.sign(a)*d**3*I).all()
                if t in (Fraction(1,3), Fraction(1,2), Fraction(1,1)):
                    rows.append([origin, ''.join(map(str,T)), str(Fraction(a,d)),
                                 str(Fraction(b,d)), str(Fraction(hs,d**8)), int(not hs)])
    write('conjugation', 'origin partners a b hilbert_schmidt_squared automorphism', rows)
    print('8 marked units, 10 valid triples and', len(samples), 'rational parameters.')
    print('Conjugation by two pulses verified on all basis products.')
    print('Squared tensor norm = 96 (1-q)(4q-1)^2. Exact order three at q=1/4.')


if __name__ == '__main__':
    check()
