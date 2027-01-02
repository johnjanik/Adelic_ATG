"""Exclude every additional zero of the averaged Bloch vector by rational bounds."""
import csv
from math import comb, factorial
from fractions import Fraction as F
from series import LAMBDA

# a=2s lambda. Bound its variation around a decimal rational.
A = F('1.57177')
DELTA = F('.00012')
N = 16
B = F(9, 25)


def polynomials():
    # p=f^2, b=z^2.  x=|f+exp(i phi)|^2.  The angular polynomials
    # E x^m and E[(f+cos phi)x^m]/f follow by extracting the constant term.
    I, Z = {}, {(0, 0): F(1)}
    for j in range(N+1):
        ci = (-1)**j*A**(2*j+1)/factorial(2*j+1)
        cz = -(-1)**j*A**(2*j+2)/factorial(2*j+2)
        for m in range(j+1):
            h = j-m
            for u in range(m+1):
                I[u, h] = I.get((u, h), 0)+ci*comb(j, m)*comb(m, u)*comb(m+1, u+1)
            for u in range(m+2):
                Z[u, h] = Z.get((u, h), 0)+cz*comb(j, m)*comb(m+1, u)**2
    return I, Z


def bernstein(poly, start, end):
    # Degree elevation on [start,end] x [0,B].
    d = max(i for i, j in poly)
    n = max(j for i, j in poly)
    powers = [[sum(F(comb(u, l)*comb(i, l), comb(d, l))
                   *start**(u-l)*(end-start)**l for l in range(min(u, i)+1))
               for u in range(d+1)] for i in range(d+1)]
    for row in powers:
        col = [F(0)]*(n+1)
        for (u, h), coeff in poly.items():
            col[h] += row[u]*coeff
        for j in range(n+1):
            yield sum(col[h]*B**h*F(comb(j, h), comb(n, h)) for h in range(j+1))


def root_numerator(z, a, upper):
    # z^2 + cos(a sqrt(1+z^2)), alternating Taylor bounds
    x = a*a*(1+z*z)
    return z*z+sum((-x)**j/F(factorial(2*j)) for j in range(13 if upper else 14))


def main():
    lo, hi = LAMBDA
    assert A-DELTA < 2*F('139.99')*lo and 2*F('140.01')*hi < A+DELTA
    # Uniform Taylor errors. Subsequent term ratios below 1/2.
    j = N+1
    assert (A**2*17*(j+2)/(j+1))/((2*j+2)*(2*j+3)) < F(1, 2)
    err_i = 2*(j+1)*17**j*A**(2*j+1)/factorial(2*j+1)
    err_z = 2*16*17**j*A**(2*j+2)/factorial(2*j+2)
    assert max(err_i, err_z) < F('1e-9')
    # Derivatives wrt a bounded by 1+4a < 8 and sqrt(17) < 5.
    I, Z = polynomials()
    with open("exclusion.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["component", "p_min", "p_max", "lower", "upper"])
        for name, poly, left, right, error in [
                ("Im/f", I, 0, 1, err_i+8*DELTA),
                ("Z", Z, 1, 4, err_z+5*DELTA),
                ("Im/f", I, 4, 9, err_i+8*DELTA)]:
            coeff = list(bernstein(poly, left, right))
            low, high = min(coeff)-error, max(coeff)+error
            assert (low > F('.1') if left == 0 else high < -F('.04'))
            w.writerow([name, left, right, float(low), float(high)])
            print("certified", name, left, right, float(low), float(high))
    for s0, s1, z1, z2 in [
            ("139.99", "140.01", ".060", ".075"), ("140", "140", ".06725", ".06726")]:
        a0, a1 = 2*F(s0)*lo, 2*F(s1)*hi
        assert root_numerator(F(z1), a0, True) < 0 < root_numerator(F(z2), a1, False)
        print("root interval", s0, s1, z1, z2)
    # At f=0 the derivative in z has magnitude > .024, off-diagonal
    # derivative > .1 by Im/f, and |z'|>.040 by series.py.
    assert 2*F('.060')/(1+F('.075')**2)*(1-(A+DELTA)/2) > F('.024')
    assert (F(5, 13)**3*F('.86')*F('.1')**2*F('.024')*F('.040')
            > F('4.6e-7'))


if __name__ == "__main__":
    main()
