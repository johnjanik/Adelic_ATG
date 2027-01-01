"""The three shared marked pulses on all middle addresses. Run with assertions."""
import csv
from fractions import Fraction as F
from itertools import product
from math import gcd, log, prod, pi, sin, cos
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'replenishment'))
from pulse import measure, over, V, Z, coupling

if not __debug__:
    raise RuntimeError("Assertions are required")

marks = F(7, 5), F(6, 5), F(7, 6)
ratios = [prod(r for i, r in enumerate(marks) if w & (4 >> i))/marks[0]
          for w in range(8)]
assert ratios[3] == ratios[4] == 1 and len(set(ratios)) == 7
others = [0, 1, 2, 5, 6, 7]
Y = np.zeros((8, 8), complex)
Y[4, 3], Y[3, 4] = -1j, 1j
Zc = np.diag([0, 0, 0, -1, 1, 0, 0, 0])
D = np.diag(np.array(ratios, float))
rates = np.array([float(sum(coupling(r))/2) for r in marks])


def table(name, header, rows):
    with open(name+'.csv', 'w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([format(v, '.14g') if isinstance(v, float) else v for v in row])


def masks(psi):
    """Exact interval arithmetic. A set bit means that extra word is allowed."""
    out = []
    for m in range(64):
        qs = [ratios[w] for i, w in enumerate(others) if m & (1 << i)]
        out.append(over(measure(psi, qs), Z if psi else V))
    for i in range(6):
        for m in range(64):
            if not m & (1 << i):
                lo, hi = out[m]
                a, b = out[m | (1 << i)]
                out[m] = max(F(0), lo-b), min(F(1), hi-a)
                assert out[m][1] >= out[m][0]
    assert sum(x[0] for x in out) <= 1 <= sum(x[1] for x in out)
    return out


def block(m, coeff=rates):
    active = {j for i, j in enumerate(others) if m & (1 << i)} | {3, 4}
    mat = [[coeff[0]*0 for _ in range(8)] for _ in range(8)]
    for j in active:
        for i in range(3):
            k = j ^ (4 >> i)
            if k in active:
                mat[j][k] = coeff[i]
    return mat


def signal(h, s):
    u = expm(1j*h*s)
    b = u @ D @ u.conj().T
    y = np.trace(Y @ b).real
    t = np.trace(Zc @ u @ Y @ u.conj().T).real/2
    mass = b[4, 4].real+b[3, 3].real
    # Compare retaining the doublet with distinguishing its two words.
    x = np.zeros_like(b)
    x[3:5, 3:5] = b[3:5, 3:5]
    off = x-np.diag(np.diag(x))
    assert np.max(abs(off-y*Y/2)) < 4e-15
    assert abs(np.trace(Zc @ u @ off @ u.conj().T)-y*t) < 4e-15
    return y, t, mass, y*t


def complete(s):
    c, h = np.cos(s*rates), np.sin(s*rates)
    return -2*prod((float(r)-1)*x*z for r, x, z in zip(marks, c, h))/float(marks[0]), 2*prod(c*h)


def lower(r):
    a, b = r.numerator, r.denominator
    admissible = [F(i, j) for i in range(1, a+1) for j in range(1, 9)
                  if a % i == 0 and b % j == 0 and gcd(i, j) == 1
                  and 3 < 4*F(i, j)**2 and F(i, j) < 2]
    assert admissible == [F(1), r]
    assert 4*r*r/3 < (3 if r == marks[0] else 2)
    finite = sum(gcd(i, 840) == b for i in range(840))/840
    finite *= 6/(a*a*pi*pi)/(3 if r == marks[0] else 1)
    return log(2/r)*log(4/3)*finite/float(sum(Z)/2)**2


base = float(marks[0])*prod(map(lower, marks))


def main():
    wt, wp = [np.array([float(sum(x)/2) for x in masks(b)]) for b in (False, True)]
    blocks = np.array([block(m) for m in range(64)])
    sample = np.array([signal(h, 1000) for h in blocks])
    table('masks', 'mask tau psi y1000 transfer1000 mass1000 contrast1000',
          [[m, wt[m], wp[m], *sample[m]] for m in range(64)])
    print('rates', *[format(x, '.14g') for x in rates])
    print('lower weights', *[format(lower(r), '.14g') for r in marks])
    print('endpoint weight', format(base, '.14g'))
    print('s, conditional Y, transfer (psi), contrast (tau), raw contrast, lifted raw Y')
    rows = []
    for s in sorted(set(range(0, 3300, 35)) | {6, 140, 500, 1000, 2000, 2960, 3290}):
        values = np.array([signal(h, s) for h in blocks])
        y, t, mass, keep = wt @ values
        tpsi = wp @ values[:, 1]
        assert np.max(abs(values[-1, :2]-complete(s))) < 5e-15
        if s:
            assert y < 0 < min(t, tpsi) and keep < 0
        lifted_y, lifted_t = complete(s)
        rows.append([s, y, y/mass, mass, t, tpsi, keep, y*tpsi,
                     base*keep, lifted_y, lifted_t, base*lifted_y])
        if s in (6, 140, 1000, 2960, 3290):
            print(s, *[format(x, '.12g') for x in
                      (y/mass, tpsi, keep, base*keep, base*lifted_y)])
    table('response', 's y conditional_y mass transfer_tau transfer_psi keep fresh raw_keep '
          'lift_y lift_transfer raw_lift_y', rows)
    print(len(rows)*64, 'exponential and phase-removal tests')


if __name__ == '__main__':
    main()
