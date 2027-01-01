"""Four original arms with two overlapping triples, at both signs of the dressing."""
from math import log, pi, sin, cos
from fractions import Fraction as F
import numpy as np
from scipy.linalg import expm
from cube import marks, rates, V, Z, table

r = marks[1]
lam = rates[1]
f = float(r)
h = log(f)
mass = log(5/4)*log(125/108)*log(49/36)/float(sum(Z)/2)**3
mass *= (6/35)/(180*36)*(6/pi**2)**2*(5/12)
window = (25/36-2/3)/(25*float(sum(V)/2))
pair_weight = (1+f)**2 * mass
P = np.diag([1., f, f, f*f])/(1+f)**2
J = np.diag([1., 0., 0., -1.])
Y = np.zeros((4, 4), complex)
Y[1, 2], Y[2, 1] = -1j, 1j


def graph(eps):
    # Gauge in which the sum of the low and high paths is real positive.
    theta = eps*h*h
    B = np.array([[np.exp(-1j*theta), np.exp(1j*theta)], [1., 1.]])
    z = np.zeros_like(Y)
    z[1:3, [0, 3]] = B
    return z + z.conj().T


def original(eps, x):
    # Compute all edges in the position gauge and check the flux and rephasing.
    b = np.zeros_like(Y)
    for i in (0, 1):
        b[1+2*i, 2*i] = np.exp(1j*eps*h*(x[0]-x[1]-i*h))
        b[2+i, i] = np.exp(1j*eps*h*(x[2]-x[1]-3*i*h))
    loop = b[3, 1]*b[1, 0]/(b[3, 2]*b[2, 0])
    assert abs(loop-np.exp(-2j*eps*h*h)) < 1e-14
    H = graph(eps)
    w = np.array([1., b[1, 0]/H[1, 0], b[2, 0]/H[2, 0], 0.], complex)
    w[3] = b[3, 1]*w[1]/H[3, 1]
    assert np.max(abs(b+b.conj().T-w[:, None]*H*w.conj())) < 1e-14


def evaluate(s, eps=1):
    theta = eps*h*h
    a, b = sin(2*s*lam*cos(theta/2)), sin(2*s*lam*sin(theta/2))
    y, tr = -(f-1)/(f+1)*a*b, a*b
    u = expm(1j*s*lam*graph(eps))
    out = u@P@u.conj().T
    assert abs(np.trace(Y@out)-y) < 4e-15
    assert abs(np.trace(J@u@Y@u.conj().T)/2-tr) < 4e-15
    assert abs(out[1, 1]-out[2, 2]) < 4e-15
    prob = (out[1, 1]+out[2, 2]).real
    drift = h*np.trace(J@(out-P)).real
    return np.array([y, prob, y/prob, tr, drift, pair_weight*window*y,
                     pair_weight*y, pair_weight*drift])


def repeated():
    # Check the neutral block and middle channel on an arbitrary correlated
    # test input. The cyclic shift only tests the operator identities.
    rng = np.random.default_rng(19)
    for size in (5, 8):
        a = rng.normal(size=2*size)+1j*rng.normal(size=2*size)
        rho = np.outer(a, a.conj())/(a.conj()@a)
        M = np.kron(np.roll(np.eye(size), 1, axis=0), np.eye(2))
        n = [0, 1, 1, 2]
        shifts = [np.linalg.matrix_power(M, j) for j in n]
        for eps in (1, -1):
            G = graph(eps)
            for s in (140, 1000, 2960):
                # Use actual shifted edges, and compare with scalar evolution.
                H = np.block([[G[i, j]*shifts[i]@shifts[j].T
                               for j in range(4)] for i in range(4)])
                full = expm(1j*s*lam*H)
                u = expm(1j*s*lam*G)
                exact = u@P@u.conj().T
                expected = sum(P[j, j]*abs(u[i, j])**2*(
                    (shifts[i]@shifts[j].T)@rho@(shifts[j]@shifts[i].T))
                    for i in range(4) for j in range(4))
                state = (full@np.kron(P, rho)@full.conj().T).reshape(4, 2*size, 4, 2*size)
                assert np.max(abs(state.trace(axis1=0, axis2=2)-expected)) < 1e-14
                reduced = state.trace(axis1=1, axis2=3)
                assert np.max(abs(reduced[1:3, 1:3]-exact[1:3, 1:3])) < 1e-14


def main():
    # Necessary endpoint tests, including the uncompressed middle.
    results = []
    for c in (1, 2, 3, 6):
        for d in range(1, 8):
            v = F(c, d)
            if v.numerator != c or v <= F(6, 7):
                continue
            for a in (1, 2, 3, 6):
                for b in range(1, 9):
                    u = F(a, b)
                    if u.numerator != a or b == 7 or u >= F(3, 2) or u*u <= v*F(18, 25):
                        continue
                    if u == r and d % 2 == 0:
                        continue
                    results.append((u, v))
    assert sorted(results) == [(1, 1), (1, r), (r, 1), (r, r)]
    assert 2*3290*lam < pi
    rng = np.random.default_rng(67)
    for _ in range(100):
        for eps in (1, -1):
            original(eps, rng.uniform(-1, 1, size=4))
    repeated()
    print('square probabilities, window and lift', format(pair_weight*window, '.12g'),
          format(pair_weight, '.12g'))
    print('s, y, probability, conditional y, transfer, depth, raw y, lifted y, drift bound')
    rows = []
    for s in sorted(set(range(0, 3300, 35)) | {6, 140, 500, 1000, 2000, 2960, 3290}):
        v = evaluate(s)
        w = evaluate(s, -1)
        assert np.max(abs(w-v*np.array([-1, 1, -1, -1, 1, -1, -1, 1]))) < 1e-14
        assert np.max(abs(v-evaluate(-s))) < 1e-14
        if s:
            assert v[0] < 0 < min(v[3], v[4])
        if s in (6, 140, 1000, 2960, 3290):
            print(s, *[format(x, '.12g') for x in v])
        rows.append([s, *v])
    table('square', 's y prob conditional_y transfer drift raw_y lifted_y drift_bound', rows)
    print('200 gauge checks, 12 shift checks with reference,', 3*len(rows), 'square evolutions')


if __name__ == '__main__':
    main()
