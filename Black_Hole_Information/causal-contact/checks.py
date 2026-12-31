"""Checks for the causal-contact study. No results depend on writing to another study."""
import csv
from fractions import Fraction as Q
import math
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'fronts'))
import check_fronts as win


def check(flag, why):
    if not flag:
        raise ArithmeticError(why)


def save(name, header, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def bounds():
    # Enclose all shell integrals independently of the old printed decimals.
    b = Q(3, 2)
    H, U, K = win.mass(b)
    B, J, _ = win.mass(b*b)
    V = win.mass(b, 1/b)[0]
    Z = win.mass(b*b, 1/b**2)[1]
    cs = Q(12, 25)
    a = H[0]-V[1], H[1]-V[0]
    d = J[0]-Z[1], J[1]-Z[0]
    lam = H[0]**2*B[0], H[1]**2*B[1]
    slope = [lam[i]*a[i]*d[i]*cs**2*U[i]*(1-1/b) for i in (0,1)]
    check(Q('4.73798e-6') < slope[0] < slope[1] < Q('4.73799e-6'), 'linear coefficient')
    print('Linear coefficient in (4.73798, 4.73799) x 10^-6.')

    # Norm, second moment, and sum of crossing envelopes except the main ratio.
    M, E, D = Q('0.027'), Q('5.2e-7'), Q('3.83e-9')
    cutoff = 32
    norm = energy = rest = count = 0
    for i in range(2, cutoff+1):
        for j in range(1, i):
            if math.gcd(i, j) != 1:
                continue
            r = Q(i, j)
            h, u, k = [p[1] for p in win.mass(r)]
            l, m, _ = [p[1] for p in win.mass(r*r)]
            weight = h**2*l
            norm += 2*weight
            t = weight**2*h*m*(1/r+1/r**2)
            energy += t*u
            if r != b:
                rest += t*k
            count += 1
    v = win.V[0]
    tail = 2/(7*v**7*cutoff**7)
    check(norm+1/(v**3*cutoff**2) < M and energy+tail < E and rest+tail < D, 'infinite tails')
    F = lam[0]**2*K[0]
    x = F*a[0]*J[0]*(1/b+1/b**2)
    y = F*H[0]*(d[0]+(J[0]-b**2*Z[1])/b)
    X, Y = Q('1.9926e-7'), Q('3.7756e-7')
    check(x > X and y > Y, 'quadratic coefficients')
    print(f'Norm, moment and crossing envelopes checked with {count} labels and analytic tails.')
    omega = Q('0.406')
    check(Q(win.log_box(2,3)[1], win.D) < omega, 'log upper bound')
    rows = []
    for t in map(Q, ['0.005', '0.01', '0.02', '0.03', '0.04', '0.05', '0.06', '0.1']):
        first = slope[0]*t*(1-2*(omega*t)**2)
        z = 2*M*t
        cap = (2*cs)**2*a[1]*d[1]*z**2/2/(1-z/3)
        if t == Q('0.03'):
            check(first-cap > Q('1.09e-7') and cap < Q('3.28e-8'), 'finite witness')
            print('At t=0.03 the three-arm contrast exceeds 1.09e-7. Pairwise bound below 3.28e-8.')
        rows.append([f'{float(v):.11g}' for v in [t, first, cap, first-cap, first-2*cap]])
    save('direct', 'time first_order_lower relay_upper signal_lower gap_lower', rows)
    rows = []
    for t in map(Q, ['0.01', '0.05', '0.1', '0.25', '0.5', '1', '1.5', '2']):
        sinc2 = (1-(omega*t)**2/24)**2
        def rem(n):
            return (2+n)*E*Q(4,3)*M*t**3/(1-M*t/2)
        c = t*t*(X*sinc2-D)-rem(1)
        k = t*t*(Y*sinc2-b*b*D)-rem(b*b)
        if t == 1:
            check(c > Q('1.35e-7') and k > Q('2.82e-7'), 'position contrasts')
            print('At t=1 the position contrasts satisfy Delta2 > 1.35e-7 and Delta3 < -2.82e-7.')
        rows.append([f'{float(v):.11g}' for v in [t, sinc2, rem(1), c, rem(b*b), k]])
    save('position', 'time sinc_squared_lower remainder2 lower2 remainder3 lower_minus3', rows)


if __name__ == '__main__':
    bounds()
