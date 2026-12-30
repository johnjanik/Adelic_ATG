"""Reconstruct the octonion product from just the first five detector shifts."""
import csv
from itertools import combinations, permutations, product
from pathlib import Path
import numpy as np
import sympy as sp

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

SOURCE = Path(__file__).resolve().parents[1]/'silence'/'shifts.csv'
I = np.eye(8, dtype=int)


def write(name, headers, rows):
    with open(name+'.csv', 'w', encoding='utf8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(headers.split())
        w.writerows(rows)


def read(row):
    M = I*0
    for b in range(8):
        c = row['start_'+str(b)]
        M[int(c[1:]), b] = 1 if c[0] == '+' else -1
    return M


with SOURCE.open(encoding='utf8') as f:
    five = [read(row) for row in csv.DictReader(f) if int(row['shift']) <= 5]


def integral(z):
    M = np.asarray(z, dtype=int)
    assert np.array_equal(M, np.asarray(z))
    return M


def flat(M):
    return sp.Matrix(M.reshape(-1, 1))


def recover():
    # No skew condition imposed in these 64-variable linear systems.
    A = np.vstack([np.kron(M, I) for M in five])
    B = np.vstack([np.kron(I, M.T) for M in five])
    p = sp.Matrix(A+B).nullspace()
    c = sp.Matrix(A-B).nullspace()
    assert len(c) == len(p) == 2
    J = np.linalg.multi_dot(five)
    assert np.array_equal(J@J, -I)
    assert all(np.array_equal(J@M, M@J) for M in five)
    # Solve for L_v by requiring L_v e_0 = v. No choice of basis of p remains.
    cone = sp.Matrix.hstack(*[flat(M) for M in [I]+five], *p)
    T = cone*cone[::8, :].inv()
    return np.stack([integral(T[:, j]).reshape(8, 8) for j in range(8)])


L = recover()
units = [[0], [0, 1], [0, 1, 6, 7], list(range(8))]
names = 'RCHO'


def product_at(b):
    # Matrices of left multiplication with the b-th position as unit.
    M = L[:, :, b].T
    assert np.array_equal(M.T@M, I)
    return np.einsum('ij,ikl->jkl', M.T, L)


def axis(v):
    i = int(np.argmax(abs(v)))
    assert abs(v[i]) == 1 and np.sum(abs(v)) == 1
    return i, int(v[i])


def test_starts():
    for i, M in enumerate(L):
        for j, N in enumerate(L):
            assert np.array_equal(M.T@N+N.T@M, 2*(i == j)*I)
    data = []
    rows = []
    for b in range(8):
        T = product_at(b)
        assert np.array_equal(T[b], I) and np.array_equal(T[:, :, b], I)
        # Recover the product of the two unused units and test the tower.
        e = L[:, :, b]
        cross = np.einsum('i,ijk,k->j', e[6], T, e[7])
        k, s = axis(e@cross)
        assert k == 1
        for subset in units:
            for i, j in product(subset, repeat=2):
                z = np.einsum('i,ijk,k->j', e[i], T, e[j])
                assert axis(e@z)[0] in subset
        for i in range(8):
            rows.append([b, i]+[('+' if a > 0 else '-')+str(c)
                                 for c, a in (axis(v) for v in T[i].T)])
        data.append([b, k, s, *[b ^ j for j in (1, 6, 7)]])
    write('origins', 'unit privileged_shift cross_sign C_axis H_extra_1 H_extra_2', data)
    write('products', 'unit left '+' '.join('right_'+str(b) for b in range(8)), rows)
    with SOURCE.open(encoding='utf8') as f:
        assert all(np.array_equal(L[j], read(row)) for j, row in enumerate(csv.DictReader(f), 1))
    # Left multiplication is linear in x but does not respect multiplication.
    assert not np.array_equal(L[1]@L[2], L[3])
    print("Five shifts recover the withheld two. All eight origins give the same privileged shift.")


def dimensions():
    skew = [np.outer(a, b)-np.outer(b, a) for a, b in combinations(I, 2)]

    def deriv(M):
        # D L_a - L_a D = L_(D a).
        return (M@L-L@M-np.einsum('ji,jkl->ikl', M, L)).flatten()
    D = np.stack([deriv(M) for M in skew], axis=1)
    assert 28-sp.Matrix(D).rank() == 14
    stabilize = np.stack([M[6:, 1:6].flatten() for M in skew], axis=1)
    assert 28-sp.Matrix(np.vstack((D, stabilize))).rank() == 4
    fix = np.stack([M[:, 1:6].flatten() for M in skew], axis=1)
    assert 28-sp.Matrix(np.vstack((D, fix))).rank() == 0
    rows = []
    for k in range(1, 8):
        B = list(L[1:k+1])
        pairs = [M@N for M, N in combinations(B, 2)]
        rank = sp.Matrix.hstack(*[flat(M) for M in B+pairs]).rank()
        assert rank == k*(k+1)//2
        rows.append([k, len(pairs), rank])
    write('rotations', 'shifts bivectors generated_lie_dimension', rows)
    print("Real derivations 14, preserving the active plane 4, fixing each marked shift 0.")


def finite():
    # All signed permutations preserving multiplication, hence fixing 1.
    # The underlying unsigned map must preserve xor, so is invertible linear.
    table = [[axis(L[i, :, j])[1] for j in range(8)] for i in range(8)]
    total = plane = 0
    allowed = []
    rays = set()
    for a, b, c in permutations(range(1, 8), 3):
        if c == a ^ b:
            continue
        P = [0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c]
        for t in product([1, -1], repeat=7):
            s = (1,)+t
            if all(s[i ^ j]*table[i][j] == s[i]*s[j]*table[P[i]][P[j]]
                   for i, j in combinations(range(1, 8), 2)):
                total += 1
                if set(P[6:]) == {6, 7}:
                    plane += 1
                    assert P[1] == 1
                    rays.add(tuple(P[1:6]))
                    if min(s[1:6]) == 1:
                        allowed.append([*P[1:6], P[6]*s[6], P[7]*s[7]])
    assert (total, plane, len(rays)) == (1344, 64, 8)
    write('markings', 'port_1 port_2 port_3 port_4 port_5 signed_6 signed_7', allowed)
    print(total, 'signed automorphisms,', plane, 'preserve the active set of rays,',
          len(rays), 'actions on five rays,', len(allowed), 'preserve the five positive shifts.')


if __name__ == '__main__':
    test_starts()
    dimensions()
    finite()
