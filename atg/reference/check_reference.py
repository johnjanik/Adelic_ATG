#!/usr/bin/env python3
"""Independent finite checks for Note 54. Requires NumPy."""
import math
import sys
from fractions import Fraction as Q
from itertools import product

sys.dont_write_bytecode = True
import numpy as np
import reference as ref


def close(x, y, eps=1e-11):
    assert math.isclose(x, y, abs_tol=eps, rel_tol=eps), (x, y)


def orbit(depths, coords):
    # Depths are exponentials. Test exact divisibility at every candidate vertex.
    a, b = math.gcd(coords[0], coords[3]), math.gcd(coords[1], coords[2])
    candidates = (Q(i, j) for i in range(1, a+1) for j in range(1, b+1)
                  if not a % i and not b % j)
    result = {}
    for r in candidates:
        labels = (1/r, r, r, 1/r)
        d = [u/l for u, l in zip(depths, labels)]
        f = [y*l for y, l in zip(coords, labels)]
        if all(t >= 1 and y % math.lcm(*range(1, math.floor(t)+1)) == 0 for t, y in zip(d, f)):
            result[r] = math.prod(-1 if t*t < 2 else 1 for t in d)
    return result


def pairs():
    for d, flip in [(Q(9, 4), -1), (Q(9, 8), 1)]:
        v = orbit([Q(5, 4), Q(5, 2), Q(5, 2), d], [4, 2, 2, 24])
        assert set(v) == {1, 2} and v[1]*v[2] == flip
    # 12 has unit 3. Other coordinates have unit 1, so the two classes differ.
    w = math.log(2)/(2*math.log(1.5))
    f = 0
    for low in product([Q(5, 4), Q(17, 12)], repeat=4):
        v = orbit([low[0], 2*low[1], 2*low[2], low[3]], [4, 2, 2, 12])
        assert set(v) == {1, 2}
        if v[1] != v[2]:
            f += math.prod(w if t*t < 2 else 1-w for t in low)
    close(f, ref.arithmetic()["isolated sector changed probability"])
    print("Partner, all 16 crossing patterns and natural sector weights passed.")


def cocycles():
    # Check all patterns, including small consecutive moves on opposite arms.
    cut = math.log(2)/2
    for q, v in product([1.01, 1.25, 1.5, 2, 4], repeat=2):
        a, b = math.log(q), math.log(v)
        for i, j in product([-1, 1], repeat=2):
            lo1 = cut+1 if j == 1 else cut-min(b, cut)/2
            lo2 = cut+1 if i == 1 else cut-min(a, cut)/2
            path = [(lo1+b+a, lo2), (lo1+b, lo2+a), (lo1, lo2+a+b)]
            s = [(-1)**sum(t < cut for t in depths) for depths in path]
            assert (s[0]*s[1], s[1]*s[2]) == (i, j)
    # Exhaust all three pairs of phase constants among roots of unity of order 6.
    m = 6
    answers = set()
    for p, n, r, s, t, u in product(range(m), repeat=6):
        if (p+r-t) % m or (n+s-t) % m or (p+s-u) % m or (n+r-u) % m:
            continue
        answers.add(((n-p) % m, (s-r) % m, (u-t) % m))
    assert answers == {(0, 0, 0), (3, 3, 3)}
    print("Composition and the two possible orientations passed.")


def laws():
    # Sum directly over all type words, all observed signs and both branches.
    for n, f, u in product(range(1, 7), [.125, .5, .73], [.125, .25]):
        words = list(product([-1, 1], repeat=n))
        law = {x: sum(math.prod((1+t*u*y)/2 for y in x) for t in (-1, 1))/2 for x in words}
        joint, reduced = 0., 0.
        for h in words:
            w = math.prod(f if t < 0 else 1-f for t in h)
            joint += w*ref.cost(u)*h.count(-1)
            for x, p in law.items():
                y = tuple(i*j for i, j in zip(x, h))
                reduced += w*p*math.log(p/law[y])
        result = ref.sector(n, u, f)
        close(joint, n*result["joint per trial"])
        close(reduced, n*result["reduced per trial"])
        if n == 2:
            close(reduced, 2*f*(1-f)*ref.cost(u*u))
    for n in [1, 2, 3, 16, 128, 1024]:
        for u in [1/16, 1/4, 1/2]:
            # Error of the Bayes rule via binomial CDF with ties split.
            w = ref.binomial(n, (1+u)/2)
            error = sum(w[:(n+1)//2]) + (0 if n % 2 else w[n//2]/2)
            assert (1-math.sqrt(1-(1-u*u)**n))/2-1e-14 <= error <= math.exp(-n*u*u/2)+1e-14
    assert ref.counts() == {"necessary count": 106907944, "sufficient count": 304949236}
    print("Direct type and sign enumeration through six observations and error bounds passed.")


def overlap():
    # Finite endpoint laws and signs, without independence of sign and class.
    rng = np.random.default_rng(54)
    for _ in range(80):
        w = rng.dirichlet(np.ones(7))
        r = rng.choice([-1, 1], size=7)
        g = rng.choice([-1, 1], size=(4, 7))
        for a, b in product(g, repeat=2):
            changed = np.outer(r*a, r*a)
            original = np.outer(b, b)
            direct = (np.outer(w, w)*(changed != original)).sum()
            close(direct, (1-np.dot(w, r*a*b)**2)/2)
    for d in [0., .01, .125, .25, .5]:
        m = (1-2*ref.arithmetic()["arm crossing"])**2
        endpoints = [(r, h, (1+r*m)/2*(d if h < 0 else 1-d))
                     for r, h in product([-1, 1], repeat=2)]
        mismatch = sum(p*q for _, h, p in endpoints for _, k, q in endpoints if h != k)
        close(ref.competition(d)["other orientation"], mismatch)
    print("Reference criterion and competing-sign example passed.")


def logmat(H):
    eig, V = np.linalg.eigh(H)
    assert min(eig) > 0
    return (V*np.log(eig)) @ V.T


def rel(A, B):
    return np.trace(A @ (logmat(A)-logmat(B)))/len(A)


def paths():
    # Noncommuting examples with exaggerated higher marks to expose errors.
    u = .12
    for n in range(2, 10):
        a = np.array([0.]+[u/(4**(i-1)) for i in range(1, n)])
        beta, delta = 2*sum(a), 2*sum(a[::2])
        distance = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
        X = a[distance]
        I = np.eye(n)
        A = I+X
        S = np.diag((-1.)**np.arange(n))
        Y = (X-S @ X @ S)/2
        E = X-Y
        if n >= 3:
            assert np.linalg.norm(Y @ E-E @ Y) > 1e-6
        eig, U = np.linalg.eigh(Y)
        p = np.diag(U.T @ A @ U)/n
        m = np.diag(U.T @ S @ A @ S @ U)/n
        close(np.max(abs(p-m[::-1])), 0.)
        div = np.dot(m, np.log(m/p))
        assert div+1e-12 >= 2*np.trace(Y @ Y)/n/(1+delta)
        assert div+1e-12 >= 4*u*u*(n-1)/n/(1+delta)
        assert div <= rel(S @ A @ S, A)+1e-12
        for flips in product([-1, 1], repeat=n-1):
            D = np.diag(np.cumprod([1]+list(flips)))
            minus = (X-D @ X @ D)/2
            full = rel(D @ A @ D, A)
            assert full <= 2*np.trace(minus @ minus)/n/(1-beta**2)+1e-12
            # Compress to connected changing runs and test their measured cost.
            cuts = [0]+[k+1 for k, s in enumerate(flips) if s == 1]+[n]
            measured = 0.
            for lo, hi in zip(cuts, cuts[1:]):
                sub = slice(lo, hi)
                _, U = np.linalg.eigh(Y[sub, sub])
                p = np.diag(U.T @ A[sub, sub] @ U)/n
                m = np.diag(U.T @ (D @ A @ D)[sub, sub] @ U)/n
                measured += np.dot(m, np.log(m/p))
            assert 4*u*u*flips.count(-1)/n/(1+delta)-1e-12 <= measured <= full+1e-12
    print("Changing path measurement, data processing and logarithm bound through size nine passed.")


def products():
    # Check the sign ensemble on a small, noncommuting orbit.
    A = np.array([[1., .1, .02], [.1, 1., .1], [.02, .1, 1.]])
    B = np.diag([1., -1., 1.])
    S = np.diag([1., 1., -1.])
    branches = [A, B @ A @ B]
    assert np.linalg.norm(branches[0] @ branches[1]-branches[1] @ branches[0]) > .001
    J = rel(S @ A @ S, A)
    ent = [0.]
    for n in range(1, 5):
        def power(M):
            P = np.eye(1)
            for _ in range(n):
                P = np.kron(P, M)
            return P
        M = sum(power(C) for C in branches)/2
        changed = [power(S @ C @ S) for C in branches]
        R = sum(changed)/2
        known = sum(rel(P, M) for P in changed)/2
        entropy = rel(R, M)
        ent.append(known)
        assert entropy <= n*J+1.e-12
        assert -1.e-12 <= known-entropy <= math.log(2)+1.e-12
        assert all(known >= ent[i]+ent[n-i]-math.log(2) for i in range(1, n))
        # A hidden application of S is exchanged by the global intervention.
        ambiguous = (power(A)+power(S @ A @ S))/2
        assert np.allclose(power(S) @ ambiguous @ power(S), ambiguous)
    print("Noncommuting mixtures, repeated branch symmetry and rate inequalities passed.")


if __name__ == "__main__":
    ref.certificate()
    print("The rational certificate on page 20 passed.")
    pairs()
    cocycles()
    laws()
    overlap()
    paths()
    products()
