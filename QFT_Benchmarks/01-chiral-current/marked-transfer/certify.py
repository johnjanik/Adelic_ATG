"""Integer Taylor and Bernstein certificate, uniform on 0 < |s| <= 3290."""
from math import factorial, comb
from fractions import Fraction as F
import numpy as np
from cube import block, masks, marks, coupling, ratios, table

L = 10**16
N = 47
R = F(61, 10)
T = 3290
A = [round(T * L * sum(coupling(r))/2) for r in marks]
for a, r in zip(A, marks):
    assert max(abs(T*z-F(a, L)) for z in coupling(r)) < F(1, 10**15)
assert 2*F(sum(A), L) + F(6, 10**15) < R
assert 3*R**(N+1)/factorial(N+1) < F(1, 10**17)
assert sum(R**n/factorial(n) for n in range(51)) + 2*R**51/factorial(51) < 500
assert all(max(coupling(r))*T < F(3, 2) for r in marks)


def polys(m):
    h = np.array(block(m, A), dtype=object)
    d = np.diag(np.array([int(210*q) for q in ratios], dtype=object))
    assert all(210*q == int(210*q) for q in ratios)
    j = np.zeros((8, 8), dtype=object)
    j[4, 3], j[3, 4] = -1, 1
    ys, ts = [], []
    for n in range(1, N+1):
        d, j = h@d-d@h, h@j-j@h
        if n % 2 == 1:
            sgn = (-1)**((n+1)//2)
            den = L**n * factorial(n)
            ys.append(F(2*sgn*d[4, 3], 210*den))
            ts.append(F(sgn*(j[4, 4]-j[3, 3]), 2*den))
    assert ys[0] == ts[0] == 0
    y, t = ys[1:], ts[1:]
    return y, t, np.convolve(y, t).tolist()


def bcoef(a):
    n = len(a)-1
    return [sum(F(comb(k, i), comb(n, i))*a[i] for i in range(k+1))
            for k in range(n+1)]


def weights(psi):
    pairs = masks(psi)
    w = [F(round(L*(a+b)/2), L) for a, b in pairs]
    assert sum(max(abs(y-a), abs(y-b)) for (a, b), y in zip(pairs, w)) < F(1, 10**14)
    return w


def main():
    wt, wp = weights(False), weights(True)
    polys_all = [polys(m) for m in range(64)]
    rows = []
    for label, j, w, sign in [('generation', 0, wt, -1), ('read_trace', 1, wt, 1),
                              ('read_psi', 1, wp, 1), ('reuse', 2, wt, -1)]:
        a = [sum(sign*z*y for y, z in zip(w, v))
             for v in zip(*(p[j] for p in polys_all))]
        b = bcoef(a)
        assert min(b) > F(1, 10**6)
        print(label, 'Bernstein min/max', format(float(min(b)), '.12g'),
              format(float(max(b)), '.12g'))
        rows.extend([[label, i, float(ai), float(bi)] for i, (ai, bi) in enumerate(zip(a, b))])
    table('bounds', 'response degree taylor bernstein', rows)
    print('64 masks, both middle laws, interval and rational polynomial checks passed')


if __name__ == '__main__':
    main()
