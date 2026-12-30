"""One pivot flip tests hidden orientation separately from a reversible phase."""
from itertools import combinations
from math import cos, sin
import numpy as np
import sympy as sp
from ports import write


def exact(r):
    words = [set(w) for w in combinations(range(2*r), r)]
    n = len(words)
    L = sp.Matrix(n, n, lambda i, j: len(words[i]-words[j]))
    layers = [L.applyfunc(lambda d: int(d == k)) for k in range(r+1)]
    J = layers[1]
    adjacency = J.eigenvals()
    ranks = sorted(adjacency, reverse=True)
    assert sum(a*adjacency[a] for a in ranks) == 0
    x = sp.Symbol('x')
    M = L.applyfunc(lambda d: x**d)
    factors = []
    for k, val in enumerate(ranks):
        P = sp.eye(n)
        for v in ranks:
            if v != val:
                P = P*(J-v*sp.eye(n))/(val-v)
        mu = (1-x)**k*sum(sp.binomial(r-k, j)**2*x**j for j in range(r-k+1))
        assert all(t.expand() == 0 for t in (M-mu*sp.eye(n))*P)
        assert val == (r-k)**2-k
        factors.append([r, k, str(val), adjacency[val], str(mu)])
    z = np.array([1 if 0 in w else -1 for w in words])
    return factors, np.asarray(L, dtype=int), z


def logm(R):
    val, V = np.linalg.eigh(R)
    assert min(val) > 0
    return (V*np.log(val))@V.conj().T


def phase_entropy(R, z):
    # Relative entropy for the pivot phase flip in a stable difference form.
    H = logm(R)
    return np.sum(((1-np.outer(z, z))*R)*H.T).real


def evolve(P, R, t):
    val, V = np.linalg.eigh(R)
    U = (V*np.exp(1j*t*np.log(val)))@V.conj().T
    return U@P@U.conj().T


def evaluate(r, D, z):
    rng = np.random.default_rng(194+r)
    n = len(D)
    P = np.diag((1.+z)/2)
    edges = (D == 1) & (z[:, None] != z[None, :])
    assert np.sum(edges) == n*r
    random = rng.normal(size=(n, 5))+1j*rng.normal(size=(n, 5))
    random /= np.linalg.norm(random, axis=1)[:, None]
    vectors = {
        'unchanged': np.ones((n, 1)),
        'phase': np.exp(1j*z*.91)[:, None],
        'partial': np.column_stack((np.full(n, cos(.43)), z*sin(.43))),
        'perfect': np.column_stack((z == 1, z == -1)).astype(float),
        'general': random,
    }
    for x in (1.e-5, .02, .2, .66):
        R = x**D/n
        d = phase_entropy(R, z)
        assert d > 0 and np.min(logm(R)[edges]) > 0
        if x < 1.e-4:
            assert abs(d/(2*r*x*x)-1) < 2.e-4
        for name, V in vectors.items():
            C = V@V.conj().T
            S = R*C
            loss = 1-phase_entropy(S, z)/d
            td2 = np.mean(1-abs(C[edges])**2)
            delta = 1-np.mean(C[edges].real)
            defect = np.linalg.norm(C.conj()*evolve(P, S, .3)-evolve(P, R, .3), 2)
            assert -1.e-9 <= loss <= 1+1.e-9
            if name in ('unchanged', 'phase'):
                assert abs(loss) < 1.e-9 and defect < 1.e-12
            else:
                assert loss > 1.e-3 and defect > 1.e-8
            if name == 'phase':
                assert delta > 1
            if name == 'perfect':
                assert abs(loss-1.) < 1.e-9
            if x < 1.e-4:
                assert abs(td2-loss) < 2.e-4
            yield [r, x, name, *[f"{t:.10g}" for t in (d, loss, td2, delta, defect)]]


def main():
    factors, data = [], []
    for r in (1, 2, 3):
        rows, D, z = exact(r)
        factors.extend(rows)
        data.extend(evaluate(r, D, z))
    write('spectrum', 'pairs k adjacency rank density_times_n', factors)
    write('phase', 'pairs x silence input_entropy fractional_loss mean_td_squared exchange_loss flow_defect', data)
    print(len(factors), 'joint eigenvalue formulas checked by exact spectral projectors.')
    print(len(data), 'pivot tests including pure phases, partial records and perfect leaks.')


if __name__ == '__main__':
    main()
