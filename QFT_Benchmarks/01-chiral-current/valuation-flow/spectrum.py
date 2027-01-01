"""Enclose the full 3-adic velocity sign response. Rational arithmetic."""
import csv
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'Black_Hole_Information'/'direction'))
from arithmetic import coupling, V, Z, LCM, DEPTH, integral, primitive, SCALE

if not __debug__:
    raise RuntimeError('Run with assertions')
N = 128
r = F(3, 2)


def save(file, names, rows):
    with open(file+'.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(names.split())
        for row in rows:
            w.writerow([format(float(x), '.15g') if isinstance(x, (float, F)) else x for x in row])


def nu(n, p=3):
    k = 0
    while n % p == 0:
        k += 1
        n //= p
    return k


def round_up(x):
    return F(-((-x.numerator*SCALE)//x.denominator), SCALE)


def tail():
    # For a>N count 3^j dividing numerator or denominator, dropping coprimality.
    # For d<=N the extra numerator term is N^-3. For d>N use zeta(3)<5/4.
    assert 3**4 <= N < 3**5
    x = F(1, 27)
    beyond = F(5, 4)*x**5*(9/(1-x)+2*x/(1-x)**2)
    return (F(1, N**2)+F(16, N**3)+beyond)/V[0]**3


def velocity():
    lam, top = coupling(r)
    assert lam > F(56134, 10**7) and top < F(56135, 10**7)
    first = l2 = higher = square = var = F(0)
    rows = []
    for a in range(2, N+1):
        for b in range(1, a):
            n = abs(nu(a)-nu(b))
            if n == 0 or gcd(a, b) != 1:
                continue
            lo, hi = coupling(F(a, b))
            var += round_up(2*hi**2*n*n)
            if F(a, b) == r:
                continue
            z = round_up(hi/lam)
            square += n*n*z
            if n == 1:
                first += z
                l2 += z*z
            else:
                higher += n*z
        integral.cache_clear()
        rows.append([a, first, l2, higher, square, var])
    save('numerators', 'numerator first l2_square higher derivative variance', rows)
    error = tail()/lam
    peak = 1/(V[0]**3*(N+1)**4*lam)
    bounds = first+error, l2+peak*error, higher+error/2, square+error
    print('lambda interval', format(float(lam), '.15g'), format(float(top), '.15g'))
    print('normalized derivative tail', format(float(error), '.12g'))
    print('all-mark upper bounds', *[format(float(x), '.12g') for x in bounds])
    # R=|z|+h. z consists of frequency-one perturbations on theta_3.
    assert bounds[0] < F(59, 100) and bounds[1] < F(1, 10)
    assert bounds[2] < F(17, 100) and bounds[3] < F(89, 100)
    assert first+higher+error < F(74, 100)
    assert F(317, 1000)**2 > F(1, 10)
    assert 1-F(74, 100)**2 > F(67, 100)**2
    mu = F(7, 11)*(1-(F(317, 1000)+F(17, 100))**2/F(167, 100))
    print('certified sine alignment exceeds', format(float(mu), '.12g'))
    assert mu > F(545, 1000)
    # Lower variance by subtracting an upper bound on all rounding errors.
    # The finite sum above is only reported as a partial upper bound.
    print('velocity variance lower and upper', float(2*lam*lam),
          float(var+2*peak*lam*tail()))


if __name__ == '__main__':
    velocity()
