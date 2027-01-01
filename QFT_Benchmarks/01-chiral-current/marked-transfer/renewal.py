"""Check the log-depth budget, the square fluctuation law and the fixed sign control."""
from math import log, pi
import numpy as np
from scipy.linalg import expm
from cube import table, V
from square import graph, P, h, lam, evaluate, pair_weight
from order import k, I, X, Zc


def debit(p):
    return ((1+p)*np.log1p(p)+(1-p)*np.log1p(-p))/2


def walk(s):
    u = expm(1j*s*lam*graph(1))
    n = np.array([0, 1, 1, 2])
    delta = n-n[:, None]
    f = abs(u)**2*np.diag(P)[None, :]
    rev = abs(u)**2*np.diag(P)[:, None]
    assert np.max(abs(f*np.exp(-h*delta)-rev)) < 1e-15
    assert abs(np.sum(f*delta*h)-evaluate(s)[4]) < 1e-15
    w = np.array([np.sum(f[delta == j]) for j in range(-2, 3)])
    assert abs(np.sum(w)-1) < 2e-15
    # For this square the population transition matrix is reciprocal.
    assert np.max(abs(f/np.diag(P)-abs(u.T)**2)) < 1e-14
    return w


def regulator():
    # One bilateral k coordinate. Compare two finite grids with trace e^{-k}.
    k0 = np.linspace(-16, 16, 257)
    ref = np.array([.25, .75])
    rng = np.random.default_rng(100)
    p = rng.exponential(size=(len(k0), 2))
    p /= p.sum()
    # Check a probability bound for the discrete regulator.
    # A second test diagonalizes a genuinely depth-changing controlled rotation.
    for beta in (1, .1, .001):
        w = np.exp(-beta*np.abs(k0))
        w /= w.sum()
        ref0 = w[:, None]*ref
        # Weight normalization on this grid is distinct from continuous 2/beta.
        assert np.sum(p*np.log(p/ref0)) <= (np.sum(p*np.log(p/ref)) +
               log(len(k0))+beta*np.sum(p*np.abs(k0[:, None]))) + 1e-14
        e = np.array([0., log(3)])
        q = np.exp(-beta*e)
        q /= q.sum()
        # Same tracial cell size in the crossed product at the two levels.
        q = q*np.exp(e)
        q /= q.sum()
        h0 = np.diag(np.log(np.kron(q, ref)))
        for s in (.03, .5, 1.5):
            mat = np.zeros((4, 4))
            mat[1, 2] = mat[2, 1] = s
            U = expm(1j*mat)
            v = rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4))
            a = v@v.conj().T
            a /= np.trace(a)
            b = U@a@U.conj().T
            assert abs(np.trace((a-b)@h0) - beta*np.trace((b-a)@np.diag(np.repeat(e, 2)))) < 1e-14


def main():
    regulator()
    # Invariant controls cannot approximate a term odd in the residue sign.
    even = k(X, I)+k(Zc, X)+k(I, Zc)
    odd = k(I, X)
    gamma = k(X, np.eye(4))
    target = k(I, even)+k(Zc, odd)
    part = (target-gamma@target@gamma)/2
    assert abs(np.linalg.norm(part, 2)-1) < 1e-14
    assert np.allclose(part, k(Zc, odd))
    w = walk(1000)
    print('square steps -2 to 2', *[format(x, '.12g') for x in w])
    print('spin debit 0.5, max total from one trace arm', format(debit(.5), '.12g'),
          format(.0563133113895/debit(.5), '.12g'))
    print('signed order shifts for supplied code at 1000')
    p = evaluate(1000)[2]
    from order import G, O, J as inp
    end = expm(1000j*G)
    resp = np.trace(O@end@(1j*inp)@end.conj().T).real/4
    print('conditional input, slope times input, pooled compressed and lifted products',
          *[format(x, '.12g') for x in (p, p*resp, evaluate(1000)[5]*resp, evaluate(1000)[6]*resp)])
    print('log-depth bound coefficient', 8*(pi**2/6-1)/float(V[0])**3)
    rows = []
    for s in (6, 140, 500, 1000, 2000, 2960, 3290):
        a = walk(s)
        mu = np.dot(a, np.arange(-2, 3))*h
        assert mu > 0 and abs(mu-evaluate(s)[4]) < 1e-14
        rows.append([s, *a, mu, mu*pair_weight])
    table('walk', 's minus2 minus1 stay plus1 plus2 mean_depth whole_orbit_lower', rows)
    print('regulator, odd component and seven walk tests passed')


if __name__ == '__main__':
    main()
