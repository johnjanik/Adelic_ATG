"""Exact rational enclosures and separate numerical tests of both null directions.

Run with OPENBLAS_NUM_THREADS=1 python3 -B checks.py in this directory.
"""
import csv
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "fronts"))
import check_fronts as win

b = Q(3, 2)
M, L2, SS = Q(".027"), Q("2.7e-6"), Q("7.27e-5")
u, v = Q(".40546"), Q(".40547")


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def table(name, fields, rows):
    with open(name+".csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def fmt(x):
    return f"{float(x):.12g}"


def subtract(x, y):
    return (x[0]-y[1], x[1]-y[0])


def constants():
    h, mu, _ = win.mass(b)
    h3, mu3, _ = win.mass(b*b)
    cross, joint, _ = win.mass(b, 1/b)
    joint3 = win.mass(b*b, 1/b**2)[1]
    e1 = subtract(mu, joint)
    e2 = subtract(h, cross)
    e3 = subtract(mu3, joint3)
    lam = tuple(h[i]**2*h3[i] for i in range(2))
    a1, a2, a3 = (Q(12, 25)*e[0] for e in (e1, e2, e3))
    de, dp = e1[0]/3, mu[0]/3
    d2, d3 = 2*e2[0], Q(5, 9)*mu3[0]
    lo, hi = win.log_box(2, 3)
    require(u < Q(lo, win.D) < Q(hi, win.D) < v, "log b")
    require(a1 > Q(".15776") and a2 > Q(".11162") and a3 > Q(".05578"), "amplitudes")
    return lam[0], a1, a2, a3, de, dp, d2, d3


lam, a1, a2, a3, de, dp, d2, d3 = constants()


def weights():
    """Symmetric coefficient sum, b coefficient of the square and sum of squares."""
    weights = {}
    rows = []
    V = win.V[0]
    for n in range(2, 33):
        for d in range(1, n):
            if gcd(n, d) == 1:
                r = Q(n, d)
                value = win.mass(r)[0][1]**2 * win.mass(r*r)[0][1]
                weights[r] = weights[1/r] = value
        if n not in (3, 4, 8, 12, 16, 24, 32):
            continue
        wsum = sum(weights.values())
        ss = sum(x*x for x in weights.values())
        pairs = sum(x*weights.get(b/r, 0) for r, x in weights.items())
        mass = wsum+1/(V**3*n**2)
        largest = 1/(V**3*(n+1)**4)
        envelope = ss+mass*largest
        pair_cap = pairs+2*mass*largest
        rows.append([n, len(weights)]+[fmt(x) for x in (mass, ss, envelope, pairs, pair_cap)])
    require(len(weights) == 646 and mass < M and envelope < SS and pair_cap < L2,
            ("signed weights", float(mass), float(envelope), float(pair_cap)))
    table("convolution", "height signed mass_cap square_part square_cap pair_part pair_cap", rows)
    print("All positive-rational cutoffs containing b: M < .027, sum of squares < 7.27e-5, b-pair sum < 2.7e-6.")


def R(t):
    """Bound per orientation, after removal of the one-insertion term."""
    require(0 <= t and M*t < 2, "majorant range")
    return 2*L2*t**2+Q(4, 3)*SS*M*t**3/(1-M*t/2)


def ratio(t):
    return R(t)/(lam*t) if t else Q(0)


def sinc_low(t):
    return 1-(v*t)**2/24


def sin_low(k):
    # For k log b in [0, pi/2] use the alternating series at the lower endpoint.
    require(0 <= k and k*v < Q("1.57"), "sine monotonicity")
    x = k*u
    return x-x**3/6+x**5/120-x**7/5040


def cos_low(k):
    require(0 <= k and k*v < Q("1.57"), "cosine monotonicity")
    x = k*v
    return 1-x*x/2+x**4/24-x**6/720


def err(t, s, denominator1, denominator2):
    x, y = ratio(t)/denominator1, ratio(s)/denominator2
    return x+y+x*y


def H(t):
    x = 2*M*t
    return x*x/2/(1-x/3)


def slice_bounds(t, s):
    # Writer propagated by -t, read by s. All rows are absolute lower estimates.
    h, k = H(t), H(s)
    one = de*sin_low(t+s)/8-(h+k+h*k)/4
    sine = sin_low(Q(3,2)*(t+s))
    scale = sinc_low(t)*sinc_low(s)*sine - err(t, s, de, dp)
    two = d2*(lam*a3)**2*de*dp*t*s*scale/8
    three = d3*(lam*a2)**2*de*dp*t*s*scale/8
    return one, two, three


def slices():
    rows = []
    for t, s in [(Q(x), Q(x)) for x in (".002", ".01", ".05", ".1", ".25", ".5", ".75", "1")]+[
            (Q(1, 2), Q(3, 2)), (Q(3, 2), Q(1, 2))]:
        values = slice_bounds(t, s)
        require(min(values) > 0, "three records")
        rows.append([fmt(a) for a in (t, s, *values)])
    table("slices", "past future first second third", rows)
    # For t,s in (0,1], compare with t+s and ts(t+s) respectively.
    r = ratio(Q(1))
    f1 = de*sin_low(2)/16-H(1)*(1+H(1)/2)/4
    factor = sinc_low(1)**2*sin_low(3)/2 - r/de-r**2/(2*de*dp)
    f2 = d2*(lam*a3)**2*de*dp*factor/8
    f3 = d3*(lam*a2)**2*de*dp*factor/8
    print("Uniform coefficients for the three commutators:", *(fmt(f) for f in (f1, f2, f3)))
    require(f1>Q(".0044") and f2>Q("3.6e-11") and f3>Q("2e-11"), "uniform slices")
    one, two, three = slice_bounds(Q(1), Q(1))
    require(one>Q(".009") and two>Q("7.5e-11") and three>Q("4.2e-11"), "unit legs")
    print("Unit legs: absolute commutator means above .009, 7.5e-11, 4.2e-11.")


def echo():
    # Earliest edges in the middle record. nu(F)-nu(E) >= 2*tau(E)-tau(PQ).
    lower_edge = d2-win.mass(b, 1/b)[0][1]
    require(lower_edge > Q(".4012"), "shifted middle mass")
    rows = []
    for t in map(Q, (".002", ".01", ".05", ".1", ".25", ".5", "1", "1.5", "2", "2.5", "3")):
        common = lam**2*a1*a3**2*dp*t*t
        envelope = sinc_low(t)**2
        unchanged = common*d2*(envelope*cos_low(t)-err(t,t,d2,dp))
        odd = common*lower_edge*(envelope*sin_low(t)-err(t,t,lower_edge,dp))
        rows.append([fmt(x) for x in (t,unchanged,odd,2*odd)])
        if t == 1:
            require(unchanged > Q("8.6e-10") and odd > Q("3e-10"), "unit-time reply")
    table("return", "duration minus_original odd_part two_phase_difference", rows)
    for eta in (Q(".25"), Q(".5"), Q(".75"), Q("1")):
        r = ratio(Q(1))
        require(err(eta, eta, lower_edge, dp) <= eta*err(1, 1, lower_edge, dp), "error scaling")
    q = lam**2*a1*a3**2*dp
    sign = q*d2*(sinc_low(1)**2*cos_low(1)-err(1,1,d2,dp))
    derivative = q*lower_edge*(sinc_low(1)**2*sin_low(1)-err(1,1,lower_edge,dp))
    print("For equal legs up to one, floors divided by t^2 and t^3:", fmt(sign), fmt(derivative))
    require(sign > Q("8.6e-10") and derivative > Q("3e-10"), "short-time bounds")


if __name__ == "__main__":
    weights()
    slices()
    echo()
