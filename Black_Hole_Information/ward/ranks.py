"""Sparse integer Ward matrices. Independent lower bounds on rank via elimination."""
from itertools import combinations as choose, combinations_with_replacement as comb
from collections import defaultdict, Counter
from math import gcd

import numpy as np

I = range(4)
H = list(comb(I, 2))
J = range(10)
CO = list(comb(J, 2))
rays = [(1, 1, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (5, 0, -3, -4)]


def rank(rows, mod):
    # Each nonzero minor modulo a prime is nonzero over Q.
    # Entries immediately reduced, (mod-1)^2 fits in int32.
    if mod >= 40000:
        raise ValueError('use a smaller prime')
    width = max(max(s, default=0) for s in rows)+1
    mat = np.zeros((len(rows), width), dtype=np.int32)
    for i, row in enumerate(rows):
        for j, a in row.items():
            mat[i, j] = a % mod
    k = 0
    for j in range(width):
        nz = np.flatnonzero(mat[k:, j])+k
        if not len(nz):
            continue
        i = nz[0]
        mat[[k, i]] = mat[[i, k]]
        mat[k] = (mat[k]*pow(int(mat[k, j]), -1, mod)) % mod
        cols = np.flatnonzero(mat[k])
        sub = np.ix_(nz[1:], cols)
        mat[sub] = (mat[sub]-mat[nz[1:], j, None]*mat[k, cols]) % mod
        k += 1
    return k


def ward(degree=2):
    # Ten field coordinates h_00,h_01,... and a symmetric 10 by 10 Hessian.
    # Last free index v contracts the *lowered* gauge parameter.
    mono = list(comb(I, degree))
    n = len(CO)*len(mono)
    rows = defaultdict(Counter)
    for ij, (a, b) in enumerate(CO):
        for k, m in enumerate(mono):
            i = ij*len(mono)+k
            for left, right in {(a, b), (b, a)}:
                r, s = H[right]
                for v, w in ((r, s), (s, r)):
                    rows[left, v, tuple(sorted(m+(w,)))][i] += 1
    return n, rows


def tdiff(w):
    # R(e_v) here has *lowered* parameter e_v, so q^v is used.
    rows = defaultdict(Counter)
    for (out, v, m), ff in w.items():
        for k in I:
            if v == k:
                continue
            scale = (1 if k > v else -1)*(-1 if k == 0 else 1)
            row = rows[out, min(k, v), max(k, v), tuple(sorted(m+(k,)))]
            for i, a in ff.items():
                row[i] += scale*a
    return list(rows.values())


def lower(v):
    return (-v[0], *v[1:])


def plane(x, y):
    # Integral covectors spanning q.x=q.y=0.
    for i, j in choose(I, 2):
        d = x[i]*y[j]-x[j]*y[i]
        if d:
            break
    basis = []
    for k in I:
        if k in (i, j):
            continue
        v = [0]*4
        v[i] = x[j]*y[k]-x[k]*y[j]
        v[j] = x[k]*y[i]-x[i]*y[k]
        v[k] = d
        basis.append(tuple(t//gcd(*v) for t in v))
    return basis


def tests(a, b, w):
    x, y = rays[a], rays[b]
    u, v = plane(x, y)
    # r(x)=-x.y and r(y)=0. Swap x,y for the other direction.
    r = tuple(-i for i in lower(y))
    ell = lower(x)
    rows = defaultdict(Counter)
    for k in range(4):  # degree 3 interpolation on the screen
        q = tuple(i+k*j for i, j in zip(u, v))
        for (out, t, m), ff in w.items():
            if not ell[t]:
                continue
            i, j, l = m
            val = q[i]*q[j]*q[l]
            der = r[i]*q[j]*q[l]+q[i]*r[j]*q[l]+q[i]*q[j]*r[l]
            for col, c in ff.items():
                rows[0, k, out][col] += c*ell[t]*val
                if k < 3:
                    rows[1, k, out][col] += c*ell[t]*der
    trans = [rows[0, k, out] for k in range(4) for out in J]
    affine = [rows[1, k, out] for k in range(3) for out in J]
    return trans, affine


def boosts(a, b):
    # Infinitesimal variation of q and h by a determinant-one boost.
    x, y = rays[a], rays[b]
    d = [[y[i]*lower(x)[j]-x[i]*lower(y)[j] for j in I] for i in I]
    rows = defaultdict(Counter)
    for ab, (s, t) in enumerate(CO):
        for m, (k, l) in enumerate(H):
            col = 10*ab + m
            g = 1 if s == t else 2
            for i in I:
                rows[s, t, min(i, l), max(i, l)][col] += g*d[i][k]
                rows[s, t, min(i, k), max(i, k)][col] += g*d[i][l]
                for h, z in ((s, t), (t, s)):
                    for j, r in (H[h], H[h][::-1]):
                        e = H.index(tuple(sorted((i, r))))
                        rows[min(e, z), max(e, z), k, l][col] += g*d[i][j]
    return list(rows.values())


def systems():
    for degree in (0, 2):
        n, w = ward(degree)
        yield 'all_degree_'+str(degree), n, list(w.values())
    yield 'volume_preserving', n, tdiff(w)
    tr, af, bal = [], [], []
    for b in range(1, 5):
        for a in range(b):
            f, g = tests(a, b, w)
            h, k = tests(b, a, w)
            tr.extend(f+h)
            af.extend(g+k)
            bal.extend([{j: r[j]-s[j] for j in r.keys() | s.keys()}
                        for r, s in zip(g, k)])
        if b == 3:
            yield 'four_rays_affine', n, tr+af
    yield 'five_rays_shifts', n, tr
    yield 'five_rays_balanced', n, tr+bal
    yield 'five_rays_affine', n, tr+af
    cov = boosts(0, 1)+boosts(2, 3)
    yield 'balanced_two_boosts', n, tr+bal+cov
    # One transverse Fourier covector and a single unbalanced dilation.
    yield 'plus_one_dilation', n, tr+bal+cov+af[:10]
    yield 'full_two_boosts', n, list(w.values())+cov
    # Local Weyl invariance. The generator at every Fourier mode is eta.
    trace = defaultdict(Counter)
    for pair, (a, b) in enumerate(CO):
        for left, right in {(a, b), (b, a)}:
            i, j = H[right]
            if i == j:
                for k in J:
                    trace[left, k][10*pair+k] += -1 if i == 0 else 1
    yield 'balanced_boosts_weyl', n, tr+bal+cov+list(trace.values())
