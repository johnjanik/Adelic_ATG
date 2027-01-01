"""Two actual triangle types, equally frequent for this conditional example."""
import csv
from math import log
import numpy as np
from scipy.linalg import expm
from scipy.optimize import root
from scipy.special import softmax
from pulse import coupling, F

c, v, y = F(6, 5), F(7, 6), F(7, 5)
types = [[F(1), c, y], [F(1), v, y]]
A = np.array([[[0, 0], [1, 0], [1, 1]], [[0, 0], [0, 1], [1, 1]]])
p = np.array(types, dtype=float)
p /= p.sum(axis=1, keepdims=True)
theta0 = np.log([float(c), float(v)])
assert np.allclose(softmax(A@theta0, axis=1), p)
H = np.zeros((2, 3, 3))
for k, r in enumerate(types):
    for i in range(3):
        for j in range(i):
            H[k, i, j] = H[k, j, i] = float(sum(coupling(r[i]/r[j]))/2)


def entropy(b):
    return -np.sum(b*np.log(b))/len(b)


def divergence(b, a):
    return np.sum(b*np.log(b/a))/len(b)


def moment(b):
    return np.einsum('ij,ijk->k', b, A)/len(b)


def model(s):
    U = np.array([expm(1j*s*h) for h in H])
    states = (U*p[:, None, :])@U.conj().transpose(0, 2, 1)
    b = states.diagonal(axis1=1, axis2=2).real
    lam = root(lambda t: moment(softmax(A@t, axis=1))-moment(b), theta0)
    g = softmax(A@lam.x, axis=1)
    assert lam.success and np.linalg.norm(moment(g)-moment(b)) < 5e-12
    C = entropy(b)-entropy(p)
    R = entropy(g)-entropy(p)
    W = np.sum((p-b)*np.log(p))/2
    assert abs(R-C-divergence(b, g)) < 1e-11
    assert abs(W-R-divergence(g, p)) < 1e-11
    assert C >= -1e-14 and C <= R+1e-11 and R <= W+1e-11
    # Reversal and exact orbit sum
    assert np.linalg.norm(U-U.transpose(0, 2, 1)) < 1e-13
    alt = sum(abs(U[k, i, j])**2*(p[k, i]-p[k, j])*log(p[k, i]/p[k, j])
              for k in range(2) for i in range(3) for j in range(i))/2
    assert abs(W-alt) < 1e-14
    return [s, C, R, W, *lam.x]


if __name__ == '__main__':
    with open('triangles.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['s', 'counts', 'charge', 'debit', 'theta_c', 'theta_v'])
        for s in sorted({1, 6, 140, 3290, *range(0, 4001, 10)}):
            row = model(s)
            w.writerow([f'{z:.13g}' for z in row])
            if s in (140, 1000, 2000, 3290):
                print('two types', *[f'{z:.9g}' for z in row])
            if s == 2000:
                assert row[1]+1e-6 < row[2] < row[3]-1e-6
