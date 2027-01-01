"""Outward bounds for the actual pulse, in nats. Rational interval arithmetic."""
import csv
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'Black_Hole_Information'/'direction'))
from arithmetic import (F, primitive, measure, joint, over, scale, plus, minus, times,
                        rounded, show, V, Z, SCALE, coupling, MASS, DEPTH, LCM)

N = 48
ZERO = F(0), F(0)
ONE = F(1), F(1)


def ln(x):
    if x < 1:
        return scale(-1, ln(1/x))
    return tuple(F(v, SCALE) for v in primitive(F(x), True))


def moments():
    # Integral of depth k against dx dy and dx dy/x up to reciprocal depth DEPTH.
    t = z = ZERO
    for j in range(1, DEPTH):
        u, v = ln(F(j)), ln(F(j+1))
        part = minus(scale(F(1, j), plus(u, ONE)), scale(F(1, j+1), plus(v, ONE)))
        t = plus(t, scale(F(1, LCM[j]), part))
        z = plus(z, scale(F(1, 2*LCM[j]), minus(times(v, v), times(u, u))))
    tail = (F(0), F(4, 2**DEPTH))  # ln(j+1) <= j
    return over(plus(t, tail), V), over(plus(z, tail), Z)


def source(r, first=False):
    m = back = ONE
    for i, d in enumerate(joint(r)):
        m = times(m, measure(i != 1, [d]))
        if first:
            back = times(back, measure(i != 1, [d, 1/d]))
    return over(minus(m, back) if first else m, times(V, times(Z, Z)))


def coefficient(r, first=False):
    w = coupling(r)
    return times(times(w, w), times(scale(r-1, source(r, first)), ln(r)))


def remainder(n):
    # 3/(V^7 Z^2) int_n^infty (2 log^2 x + log x) x^(-10) dx
    l = ln(F(n))[1]
    u = (2*l*l+l+F(4*l+1, 9)+F(4, 81))/(9*n**9)
    return F(0), 3*u/(V[0]**7*Z[0]**2)


def report(label, x, digits=19):
    print(label, *show(x, digits))


def main():
    mt, mz = moments()
    c = ln(Z[0]/V[1])[0], ln(Z[1]/V[0])[1]
    fuel = minus(c, mt)
    price = minus(ln(F(3)), scale(F(2, 3), ln(F(2))))
    for label, x in [('V', V), ('Z', Z), ('trace mean k', mt), ('marked mean k', mz),
                     ('trace resource', fuel), ('resource bits', over(fuel, ln(F(2)))),
                     ('fresh triples/site floor', over(price, fuel))]:
        report(label, x)
    assert source(F(2), True) == MASS
    total = ZERO
    rows = []
    for a in range(2, N+1):
        part = ZERO
        for b in range(1, a):
            if gcd(a, b) == 1:
                part = plus(part, rounded(coefficient(F(a, b))))
        total = plus(total, part)
        rows.append([a, *show(part, 24), *show(total, 24)])
    with open('marks.csv', 'w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['numerator', 'increment_lo', 'increment_hi', 'sum_lo', 'sum_hi'])
        out.writerows(rows)
    report('numerator tail', remainder(N), 22)
    total = plus(total, remainder(N))
    report('c2', total, 22)
    report('weak supply multiplier', over(price, total), 4)
    for r in [F(3, 2), F(2)]:
        first = coefficient(r, True)
        ratio = over(first, total)
        report(f'{r} all', coefficient(r), 22)
        report(f'{r} first mass', source(r, True))
        report(f'{r} first', first, 22)
        report(f'{r} first share', ratio, 10)
        if r == F(3, 2):
            assert F(9838, 10000) < ratio[0] < ratio[1] < F(9839, 10000)
    assert F('4.065e-8') < total[0] < total[1] < F('4.066e-8')


if __name__ == '__main__':
    main()
