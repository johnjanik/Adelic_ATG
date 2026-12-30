"""Exact pivot-graph constants, and tests of the one-observable certificate."""
from itertools import combinations
from math import pi
import numpy as np
import sympy as sp
from ports import write


def exact(r):
    W = [set(w) for w in combinations(range(2*r), r)]
    n = len(W)
    D = sp.Matrix([[len(a-b) for a in W] for b in W])
    J = sp.Matrix([[int(len(a ^ b) == 2 and 0 in (a ^ b)) for b in W] for a in W])
    L = r*sp.eye(n)-J
    assert L.rank() == n-1 and L*sp.ones(n, 1) == sp.zeros(n, 1)
    G = (L+sp.ones(n)/n).inv()
    R = sp.Matrix(n, n, lambda i, j: G[i, i]+G[j, j]-2*G[i, j])
    assert max(R) == R[0, -1]
    x = sp.Symbol("x")
    rho = D.applyfunc(lambda d: x**d/n)
    assert sp.trace(J*rho) == r*x
    assert sp.trace(J**2*rho) == r+r*(r-1)*x
    slopes = sorted(L.eigenvals())
    assert slopes[0] == 0 and slopes[1] == (2 if r == 1 else 1)
    f = G[:, 0]-G[:, -1]
    assert (f.T*L*f)[0] == R[0, -1] == f[0]-f[-1]
    return (n, R[0, -1], n*r*max(R), slopes[1]), [np.array(t, dtype=float) for t in (J, D, L, f)]


def num(r, const, arrays):
    J, D, L, f = arrays
    n, _, cap, _ = const
    f = f.flatten()
    maxerr = 0
    rng = np.random.default_rng(237+r)
    x = .16
    rho = x**D/n
    err_ratios = []
    for k in range(12):
        V = rng.normal(size=(n, 4))+1j*rng.normal(size=(n, 4))
        V /= np.linalg.norm(V, axis=1).max()
        if k >= 10:
            V = np.column_stack((np.cos(.001*f), np.sin(.001*f)))
        W = V @ V.conj().T
        state = rho*W
        q = np.trace(state).real
        delta = 1-np.trace(state @ J).real/(r*x*q)
        energy = np.trace(V.conj().T @ L @ V).real/(n*r*q)
        maxerr = max(maxerr, abs(delta-energy))
        for i, j in combinations(range(n), 2):
            assert np.linalg.norm(V[i]-V[j])**2 <= float(cap)*q*delta+2e-13
        if k >= 10:
            distinguish = 1-abs(W[0, -1])**2
            err_ratios.append(distinguish/(delta*float(cap)))
    assert maxerr < 1e-13 and abs(err_ratios[-1]-1) < 2.e-6
    return maxerr, err_ratios[-1]


def retry():
    rng = np.random.default_rng(793)
    for q in [.01, .125, .25, .6, .9, .99]:
        c, b = [np.exp(2j*pi*rng.random(500))*np.sqrt(rng.random(500)) for _ in range(2)]
        loss = 1-((1-q)*b/(1-q*c)).real
        assert min(loss-q*(1-c.real)/(1+q)) >= 0
        assert abs((1-(1-q)/(1+q))-2*q/(1+q)) < 1.e-14
    print("Retry bound and phase-flip equality verified.")


def main():
    rows = []
    for r in (1, 2, 3):
        constants, arrays = exact(r)
        error, ratio = num(r, constants, arrays)
        rows.append((r, *constants, f"{error:.3e}", f"{ratio:.8f}"))
    write("witness", "pairs words maximum_resistance td_squared_constant gap identity_residual saturation",
          rows)
    retry()
    print("Normalized statistics, scalar silence test and sharp resistance constants verified.")


if __name__ == "__main__":
    main()
