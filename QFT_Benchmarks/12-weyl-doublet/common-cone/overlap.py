"""Rational certificates for different omissions and permutation-invariant transfers."""
import csv
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from exclusion import A, DELTA, N, B, LAMBDA

if not __debug__:
    raise RuntimeError("Use python without -O")


def bernstein(poly, x0, x1, bmax):
    # Coefficients of the polynomial on the indicated rectangle.
    nx = max(i for i, _ in poly)
    nb = max(j for _, j in poly)
    for i in range(nx+1):
        tab = [sum(F(comb(u, l)*comb(i, l), comb(nx, l))
                   *x0**(u-l)*(x1-x0)**l for l in range(min(u, i)+1))
               for u in range(nx+1)]
        column = [F(0)]*(nb+1)
        for (u, v), value in poly.items():
            column[v] += tab[u]*value
        for j in range(nb+1):
            yield sum(column[v]*bmax**v*F(comb(j, v), comb(nb, v)) for v in range(j+1))


def intersection():
    # X=|f+U+V|^2 for independent Haar unit phases. E|U+V|^(2m)=binom(2m,m).
    poly = {(0, 0): F(1)}
    for j in range(N+1):
        c = (-1)**(j+1)*A**(2*j+2)/factorial(2*j+2)
        for m in range(j+1):
            v = j-m
            for u in range(m+2):
                l = m+1-u
                term = c*comb(j, m)*comb(m+1, u)**2*comb(2*l, l)
                poly[u, v] = poly.get((u, v), 0)+term
    j = N+1
    assert A*A*17 < (2*j+3)*(2*j+4)/2
    remainder = 2*16*17**j*A**(2*j+2)/factorial(2*j+2)
    assert remainder < F('1e-9')
    # |d/da(1-X h_a(X+b))| <= sqrt(X) <= 4
    assert A-DELTA < 2*F("139.8")*LAMBDA[0] and 2*F("140.01")*LAMBDA[1] < A+DELTA
    for i in range(4):
        terms = list(bernstein(poly, i, i+1, F('.57')**2))
        err = 4*DELTA+remainder
        yield [i, i+1, min(terms)-err, max(terms)+err]


def masks():
    # Pointwise cubic majorant for arbitrary phases, including m=3 aliases.
    q0, q1, q2 = map(F, ("-.95", ".1485", "-.00555"))
    for x in (11, 16):
        assert q0+q1*x+q2*x*x > 0
    assert (A+DELTA)**2*(11+B) < 4*F('3.14')**2
    for a in (A-DELTA, A+DELTA):
        poly = {(0, 0): q0, (1, 0): q1, (2, 0): q2}
        for j in range(10):
            c = (-1)**j*a**(2*j+2)/factorial(2*j+2)
            for k in range(j+1):
                poly[k, 0] = poly.get((k, 0), 0)+c*comb(j, k)*B**(j-k)
        for x in (F(0), F(11, 2)):
            coeff = list(bernstein(poly, x, x+F(11, 2), 0))
            assert min(coeff) > F(".0027")
            yield [a, x, x+F(11, 2), min(coeff)]
    upper = 1+4*q0+28*q1+252*q2
    print("symmetric upper bound for longitudinal polarization", float(upper))
    assert upper == -F(".0406")


def table(name, header, rows):
    with open(name+".csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(header.split())
        for row in rows:
            w.writerow([format(float(x), '.14g') for x in row])


def main():
    values = list(intersection())
    table("overlap", "p0 p1 lower upper", values)
    top = max(r[3] for r in values)
    print("two omissions upper bound for longitudinal polarization", float(top))
    assert top < -F(".13")
    # gamma = (5/13)*.13 = .05
    assert F(5, 13)*F(".13") == F(".05")
    table("masks", "a X0 X1 min_coefficient", masks())


if __name__ == "__main__":
    main()
