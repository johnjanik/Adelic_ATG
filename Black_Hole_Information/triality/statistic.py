"""Exact pivot statistic and entropy cost of the measured partner flag."""
from itertools import combinations
from math import comb, atanh
import sympy as sp
from frame import write


def matrices(r):
    A = [set(t) for t in combinations(range(2*r), r)]
    n = len(A)
    D = sp.Matrix(n, n, lambda i, j: len(A[i]-A[j]))
    W = sp.Matrix(n, n, lambda i, j: int(D[i, j] == 1 and 0 in (A[i] ^ A[j])))
    Z = sp.diag(*[1 if 0 in a else -1 for a in A])
    P = [sp.diag(*[int((0 in a) != (j in a)) for a in A]) for j in range(1, 2*r)]
    return A, D, W, Z, P


def projectors(W):
    eye = sp.eye(W.rows)
    vals = W.eigenvals()
    for y in sorted(vals, key=lambda v: -v):
        P = eye
        for z in vals:
            if y != z:
                P = P*(W-z*eye)/(y-z)
        yield int(y), P


def check(r):
    A, D, W, Z, hits = matrices(r)
    n = len(A)
    x = sp.Symbol('x')
    J = D.applyfunc(lambda e: int(e == 1))
    M = D.applyfunc(lambda e: x**e)
    S = Z*M*Z
    assert W**2+W-r*sp.eye(n) == J and Z*W*Z == -W
    assert (M*S-S*M).applyfunc(sp.expand).is_zero_matrix
    assert sum(hits, sp.zeros(n)) == r*sp.eye(n)
    for a, P in enumerate(hits, 1):
        assert (P*W == W*P) == (r == 1)
        idx = [i for i in range(n) if P[i, i]]
        # Conditional state factors on a hit. Check all its entries.
        for i in idx:
            for j in idx:
                u = int((0 in A[i]) != (0 in A[j]))
                d = len((A[i]-A[j])-{0, a})
                assert M[i, j] == x**(u+d)
    nu = [(1-x)**k*sum(comb(r-k, i)**2*x**i for i in range(r-k+1)) for k in range(r+1)]
    proj = dict(projectors(W))
    assert set(proj) == set(range(-r, r+1))-{0}
    assert sum(proj.values(), sp.zeros(n)) == sp.eye(n)
    rows = []
    for y, P in proj.items():
        k = r-abs(y)
        d = comb(2*r-1, k)-(comb(2*r-1, k-1) if k else 0)
        assert P.trace() == d and Z*P*Z == proj[-y]
        a = k+(y < 0)
        b = k+(y > 0)
        assert ((M-nu[a]*sp.eye(n))*P).applyfunc(sp.expand).is_zero_matrix
        assert ((S-nu[b]*sp.eye(n))*P).applyfunc(sp.expand).is_zero_matrix
        rows.append([r, y, d, a, b, str(sp.factor(sp.cancel(nu[a]/nu[b])))])
    # The original and leaked densities belong to both common subalgebras.
    # Check on a basis that both expectations commute with the pivot leak.
    def elements(N):
        return [v for p in proj.values() for v in ([p, p*Z] if N else [p])]
    for full in (False, True):
        col = elements(full)
        V = sp.Matrix.hstack(*(m.reshape(n*n, 1) for m in col))
        gram = V.T*V
        assert gram.is_diagonal() and all(v > 0 for v in gram.diagonal())
        # E = V gram^(-1) V^T. The invariant range reduces the self-adjoint Ad Z.
        VZ = sp.Matrix.hstack(*[(Z*m*Z).reshape(n*n, 1) for m in col])
        assert V*gram.inv()*(V.T*VZ) == VZ
        for h in range(r+1):
            v = D.applyfunc(lambda t: int(t == h)).reshape(n*n, 1)
            assert V*gram.inv()*(V.T*v) == v
    return rows


def entropy(r, x, p=1.):
    f = [sum(comb(m, j)**2*x**j for j in range(m+1)) for m in range(r+1)]
    n = comb(2*r, r)
    val = 0.
    for k in range(r):
        d = comb(2*r-1, k)-(comb(2*r-1, k-1) if k else 0)
        u, v = (1-x)**k*f[r-k], (1-x)**(k+1)*f[r-1-k]
        t = (u-v)/(u+v)
        val += 2*d*(u+v)/n*p*t*atanh(p*t)
    return val


def main():
    rows, ent = [], []
    for r in range(1, 4):
        rows += check(r)
        for x in (1.e-5, .01, .1, .2, .5, .9):
            d = entropy(r, x)
            hit = 2*x*atanh(x)
            assert (r == 1 and abs(d-hit) < 1.e-12) or (r > 1 and d > hit)
            q = .25
            for p in (0., .5, .75, 1.):
                quiet = entropy(r, x, p)
                flag = q*quiet+(1-q)*hit
                assert abs(quiet-d) < 1.e-12 if p == 1 else quiet < d
                ent.append([r, x, p, *[f'{v:.12g}' for v in (d, hit, quiet, flag, flag/d)]])
        print(r, 'pairs:', 2*r, 'likelihood levels, pivot algebra dimension', 4*r)
    write('statistic', 'r W rank rho_index flip_index ratio', rows)
    write('cost', 'r x retained_coherence input hit quiet joint_q_quarter joint_fraction', ent)
    print('All hit restrictions and both expectation squares verified exactly.')


if __name__ == '__main__':
    main()
