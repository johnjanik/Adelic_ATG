"""Tests of local accepted states with and without the number of retries."""
from fractions import Fraction as F
import sympy as sp
import numpy as np
from rigidity import write
from centers import data, f


def exact():
    q, c = sp.symbols('q c')
    z = sp.symbols('z')
    a = (1-q)/(1-q*c)
    b = (1-q)/(1-q*c**2)
    assert sp.cancel(b-a**2-q*(1-q)*(1-c)**2/((1-q*c**2)*(1-q*c)**2)) == 0
    d = (1-q)/(1-q*(2*c-1))
    assert sp.cancel(d-a**2-a*(1-a)**2/(2-a)) == 0
    h1, h2 = z*(1-q*c)/(1-q), z**2*(1-q*c**2)/(1-q)
    assert sp.cancel(h2-h1**2+z**2*q*(1-c)**2/(1-q)**2) == 0
    q, t = F(1, 4), F(1, 2)
    A, D, _ = data(3)
    G = sp.Matrix(20, 20, lambda i, j: t**int(D[i, j]))
    H = (G-sp.Rational(q)*G.multiply_elementwise(G))/(1-sp.Rational(q))
    assert all(a == 1 for a in H.diagonal()) and min(H) > 0
    assert min(H.eigenvals()) == sp.Rational(5, 192)
    assert G == H.multiply_elementwise(G.applyfunc(lambda u: (1-q)/(1-q*u)))
    print('Exact identities for two waiting conventions. Compensating hit minimum eigenvalue',
          min(H.eigenvals()))


def pair_error(S):
    n = len(S)//2
    T = S.reshape(2, n, 2, n)
    P = np.trace(T, axis1=1, axis2=3)
    B = np.trace(T, axis1=0, axis2=2)
    return np.linalg.norm(S-np.kron(P, B), ord='nuc')


def examples(q, t, x):
    A, D, _ = data(3)
    n = len(A)
    I = [j for a in [0, 1] for j, w in enumerate(A) if a in w and 1-a not in w]
    M = D[I][:, I]
    C = t**M
    K = (1-q)/(1-q*C)
    R = x**M/len(I)
    for name, H in [('clean', np.ones_like(K)), ('compensating', C/K)]:
        G = H*K
        e0, e1, e = [pair_error(R*V) for V in (H, H*C, G)]
        if name == 'clean':
            assert max(e0, e1) < 1.e-13
            a = (1-q)/(1-q*t)
            b = (1-q)/(1-q*t*t)
            assert e >= x*x*(b-a*a)-1.e-13 > 0.
        else:
            assert e < 1.e-13 and e0 > 1.e-9 and e1 > 1.e-9
        yield [x, name, *[f'{v:.11g}' for v in (e0, e1, e, f(3, x)/n, f(3, t*x)/n)]]


def stability():
    rng = np.random.default_rng(37)
    A, D, _ = data(3)
    J = np.equal(D, 1).astype(float)
    v, Q = np.linalg.eigh(J)
    masks = []
    for l in (9, 3, -1, -3):
        V = Q[:, np.isclose(v, l)]
        B = 20*(V@V.T)/V.shape[1]
        masks.append([B[D == j].mean() for j in range(4)])
    for _ in range(400):
        h = rng.dirichlet(np.ones(4))@np.array(masks)
        assert h[2] >= 2*h[1]-1-1.e-12
        assert all(1-h[d] <= d*(1-h[1])+1.e-12 for d in range(1, 4))
        q = rng.uniform(.05, .95)
        g = (1-q)/(1-q*h)
        assert g[2]-g[1]**2 >= g[1]*(1-g[1])**2/(2-g[1])-1.e-12
    print('Four hundred symmetric positive Gram matrices satisfy the stability estimate.')


if __name__ == '__main__':
    exact()
    stability()
    rows = []
    for x in (.001, .01, .05, .2, .5, .8):
        rows.extend(examples(.25, .5, x))
    write('waiting', 'x hits error_zero error_one error_forgotten initial_peak quiet_peak', rows)
    print('All first-pair errors computed by partial trace.')
