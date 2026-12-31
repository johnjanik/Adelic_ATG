"""Checks for the second cut. Run in this directory with Python 3, NumPy and SciPy."""
import csv
from fractions import Fraction as Q
from math import comb, exp, log, log2, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def close(a, b, eps=2.e-10):
    check(abs(a-b) < eps*(1+abs(b)), (a, b))


def save(name, columns, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def mul(f, g):
    out = [Q(0)]*(len(f)+len(g)-1)
    for j, x in enumerate(f):
        for k, y in enumerate(g):
            out[j+k] += x*y
    return out


def integ(f, a=Q(0), b=Q(1)):
    return sum(x*(b**(j+1)-a**(j+1))/(j+1) for j, x in enumerate(f))


def pulse(a, r):
    # f(u) = C * [(u/r-a)(a+1-u/r)]^2 on (ar,(a+1)r)
    prod = mul([-a, 1/r], [a+1, -1/r])
    return mul(prod, prod)


def der(f):
    return [j*x for j, x in enumerate(f) if j]


def sigma(r, a=Q(1), b=Q(1)):
    # Im <xi_(a,r), xi_(b,1)> with pi*C^2=105/2.
    lo, hi = max(r*a, b), min(r*(a+1), b+1)
    if hi <= lo:
        return Q(0)
    return Q(105, 2)*integ(mul(pulse(a, r), der(pulse(b, Q(1)))), lo, hi)


def norm():
    # Twice the current norm is the full fractional Sobolev double integral.
    # Use f(v)=v^2(1-v)^2, dropping C temporarily. Split off both exterior tails.
    f = pulse(Q(0), Q(1))
    terms = {(i, n-1-i): f[n] for n in range(1, len(f)) for i in range(n)}
    square = sum(c*d/Q(i+k+1)/Q(j+l+1) for (i,j), c in terms.items()
                 for (k,l), d in terms.items())
    exterior = 4*integ(mul(f, f)[1:])
    m_pi = Q(105,4)*(square+exterior)
    check(m_pi > 0, 'positive norm')
    # Independent check by integration by parts of the logarithmic kernel.
    def integrand(v):
        coeff = der(f)
        # t = v-u in the inner integral over u in (0,v).
        powers = [sum(c*comb(n,j)*v**(n-j)*(-1)**j
                      for n,c in enumerate(coeff) if n>=j) for j in range(4)]
        inside = sum(float(x)*v**(j+1)*(log(v)-1/(j+1))/(j+1)
                     for j,x in enumerate(powers))
        return -2*(2*v-6*v*v+4*v**3)*inside
    close(quad(integrand,0,1,epsabs=1.e-13)[0]*52.5, float(m_pi))
    print(f"pi times the squared wave norm = {m_pi}.")
    return float(m_pi)/pi


def scan(m):
    left, right = Q(3,8), Q(7,4)
    a = Q(3,4)
    z = exp(-m/2)
    check(sigma(Q(1), b=a) == -Q(45603,262144), 'alignment')
    check((1+right)/(1+left) == 2 and 2-right == Q(1,4), 'edge inversion')
    def contrast(r):
        return z*sin(2*float(sigma(Q(r), b=a)))
    print(f"Alignment contrast {abs(contrast(1)):.10f}. Scale support hull [3/8,7/4].")
    save('scan', 'scale signed_contrast',
         [(f"{i/400:.5f}", f"{contrast(Q(i,400)):.13g}") for i in range(120, 761)])
    rows = []
    for k in (2, 3, 4, 6, 8, 10, 12):
        level = 10.**(-k)
        test = lambda r: abs(contrast(r))-level
        l = brentq(test, float(left), .55, xtol=1.e-14)
        r = brentq(test, 1.22, float(right), xtol=1.e-14)
        ratio = (1+r)/(1+l)
        offset = ratio-r
        rows.append([f'{level:.0e}']+[f'{v:.10f}' for v in
                     [l,r,ratio,offset,(l-float(left))/level**.25,
                      (float(right)-r)/level**.25]])
    save('thresholds', 'threshold left right width_ratio offset left_scaled right_scaled', rows)
    for edge, sign, factor in [(left,1,2), (right,-1,1)]:
        h = Q(1,10**6)
        near = float(abs(sigma(edge+sign*h, b=a))/(factor*h)**4)
        close(near, 35/(4*float(edge)**2), 3.e-5)
    print("Verified both fourth-order edges and seven threshold pairs.")


def chain(m):
    # A past step is the inverse of the forward ratio. Absolute phases agree.
    ratio = Q(17,16)
    angle = [sigma(ratio**i) for i in range(14)]
    check(angle[11] != 0 and angle[12] == angle[13] == 0, 'separation')
    # For s>=0 the imaginary product <f,V_s f> is -sigma(exp(s)).
    S = [-v for v in angle]
    values = [S[1]]+[S[n-1]-S[n]+S[1] for n in range(2,14)]
    check(all(Q(0)<v<Q(1,2) for v in values), 'invertibility')
    rows = [(j, str(x), f"{float(x):.11f}", f"{sin(2*float(x)):.11f}")
            for j,x in enumerate(values,1)]
    save('chain', 'step angle_fraction angle abs_sine', rows)
    print(f"Step 17/16. Smallest |sin(2 theta)| {min(sin(2*float(x)) for x in values):.10f}.")
    print(f"Cosine vacuum error bound at 256 disjoint copies {sqrt((exp(m)-1)/256):.8f}.")


def flags():
    # Earlier rigorous enclosures, arm two and arm three respectively.
    with open(Path(__file__).parent/'../fronts/domains.csv',encoding='utf-8') as f:
        domain = {r['quantity']:r for r in csv.DictReader(f)}
    for name in ['h','mu_squared_label']:
        h = float(domain[name]['midpoint'])
        check(0<h<.5, 'range')
        print(f"{name}: p={h:.10f}, flag entropy <= {-h*log2(h)-(1-h)*log2(1-h)+1.e-9:.9f} bits.")


if __name__ == "__main__":
    m = norm()
    scan(m)
    chain(m)
    flags()
