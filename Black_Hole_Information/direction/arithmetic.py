"""Directed bounds for the quadratic pulse response on the full first edge.

All comparisons are exact. The final printed decimals are rounded outwards.
"""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, lcm, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

SCALE = 10**24
DEPTH = 56
TERMS = 26
LIMIT = 36

# L_n >= 2^(n-1). Sum of the upper bounds 1/(k 2^(k-1)), k >= DEPTH.
TAIL = F(4, DEPTH * 2**DEPTH)
LCM = [1]
for n in range(1, DEPTH + 1):
    LCM.append(lcm(LCM[-1], n))
    assert LCM[-1] >= 2**(n-1)
assert 2*SCALE*9 < 8*(2*TERMS+1)*3**(2*TERMS+1)


def ceil(x):
    return -(-x.numerator//x.denominator)


@lru_cache(None)
def log_floor(x):
    """Lower sum, with error < TERMS+1 integer units, for 1 <= x <= 2."""
    assert 1 <= x <= 2
    a, b = x.numerator-x.denominator, x.numerator+x.denominator
    return sum(2*SCALE*a**k//(k*b**k) for k in range(1, 2*TERMS, 2))


@lru_cache(None)
def primitive(w, state):
    # Primitive of dw/w for state and dw/w^2 for trace.
    if not state:
        a, b = w.numerator, w.denominator
        y = (-b*SCALE)//a
        return y, y+1
    k = (w.numerator//w.denominator).bit_length()-1
    y = k*log_floor(F(2))+log_floor(w/2**k)
    return y, y+(k+1)*(TERMS+1)


def measure(state, moves):
    return integral(state, tuple(sorted(set(moves) | {F(1)})))


@lru_cache(None)
def integral(state, moves):
    # Every target reciprocal coordinate must lie in [1,DEPTH).
    start, stop = max(moves), DEPTH*min(moves)
    lo, hi = 0, ceil(TAIL*SCALE)
    if start < stop:
        grid = {start, stop}
        for d in moves:
            grid.update(d*j for j in range(int(start/d)+1, ceil(stop/d)))
        xs = sorted(grid)
        for u, v in zip(xs, xs[1:]):
            idx = 1
            for d in moves:
                a, b = d.numerator, d.denominator
                level = (u.numerator*b)//(u.denominator*a)
                size = LCM[level]
                idx = lcm(idx, b*(size//gcd(a, size)))
            left, right = primitive(u, state), primitive(v, state)
            lo += max(0, (right[0]-left[1])//idx)
            hi += (right[1]-left[0]+idx-1)//idx
    return F(lo, SCALE), F(hi, SCALE)


def times(x, y):
    assert x[0] >= 0 and y[0] >= 0
    return x[0]*y[0], x[1]*y[1]


def over(x, y):
    assert x[0] >= 0 and y[0] > 0
    return x[0]/y[1], x[1]/y[0]


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def minus(x, y):
    return x[0]-y[1], x[1]-y[0]


def scale(c, x):
    return (c*x[0], c*x[1]) if c >= 0 else (c*x[1], c*x[0])


def rounded(x):
    # Keep denominators bounded when summing over rational moves.
    return F(int(x[0]*SCALE//1), SCALE), F(ceil(x[1]*SCALE), SCALE)


V = measure(False, ())
Z = measure(True, ())
Q = (F(2), F(2), F(1, 4))


def joint(t):
    return t, t, 1/t**2


def edge(extra):
    """Unnormalized triple mass of the first edge with extra target, pulled back."""
    def cell(back):
        val = F(1), F(1)
        for j, (q, h) in enumerate(zip(Q, extra)):
            moves = [q, h] + ([1/q] if back else [])
            val = times(val, measure(j != 1, moves))
        return val
    a, b = minus(cell(False), cell(True))
    return max(a, F(0)), b


BASE = edge(joint(F(1)))
MASS = over(BASE, times(times(Z, Z), V))


def fraction(t, upper, reflected):
    r = joint(t)
    if reflected:
        r = r[::-1]
    if upper:
        r = tuple(x*y for x, y in zip(Q, r))
    a, b = over(edge(r), BASE)
    return a, min(b, F(1))


def coupling(t):
    d = over(measure(False, [t]), V)
    return times(times(d, d), over(measure(False, [t*t]), V))


def show(x, digits=17):
    def fmt(n):
        whole, frac = divmod(abs(n), 10**digits)
        return ("-" if n < 0 else "")+str(whole)+"."+str(frac).zfill(digits)
    return fmt(x[0]*10**digits//1), fmt(ceil(x[1]*10**digits))


def root_hi(x):
    return F(1+isqrt((x*SCALE*SCALE)//1), SCALE)


@lru_cache(None)
def tail_strip(a):
    """Upper bound on the sum of both directions for a fixed numerator."""
    acc = 0
    for b in range(1, a):
        if gcd(a, b) != 1:
            continue
        # y is divisible by the denominator and the input shell modulus.
        w = LCM[min(DEPTH, a//b)]
        z = LCM[min(DEPTH, (a*a)//(b*b))]
        fac = F(gcd(w, b), w)**4 * F(gcd(z, b*b), z)**2
        acc += ceil(SCALE * fac * (F(a, b)-F(b, a)) / a**8)
    return F(acc, SCALE)


def tail(n):
    k = 144
    finite = sum(tail_strip(a) for a in range(n+1, k+1))
    harmonic = sum(F(1, j) for j in range(1, k+1))
    return (finite+(harmonic+F(1, 6))/(6*k**6))/V[0]**6


def run(limit):
    zero = F(0), F(0)
    order = [(up, ref) for ref in (False, True) for up in (False, True)]
    totals = [zero]*4
    norm = F(0)
    rows = []
    for a in range(2, limit+1):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            t = F(a, b)
            lam = coupling(t)
            norm += lam[1]*(root_hi(t)+root_hi(1/t))
            for i, (up, ref) in enumerate(order):
                pair = plus(*(scale(h-1, fraction(h, up, ref)) for h in (t, 1/t)))
                square = times(lam, lam)
                term = rounded((scale(pair[0], square)[0], scale(pair[1], square)[1]))
                totals[i] = plus(totals[i], term)
        if a in (6, 12, 18, 24, 32, limit):
            err = tail(a)
            bounds = [plus(z, (-err, err)) for z in totals]
            r = scale(F(1, 2), minus(plus(bounds[0], bounds[3]),
                                     plus(bounds[1], bounds[2])))
            rows.append([a, show((err, err))[1], *show(r)])
    norm += 3/(2*limit**2*V[0]**3)
    return bounds, r, rows, norm


def signed_product(x, y):
    values = [i*j for i in x for j in y]
    return min(values), max(values)


def envelope(bounds, norm, lo, hi):
    """Range of r(s)/s^2 and activation for lo <= |s| <= hi, including the limit."""
    z = (lo*lo, hi*hi)
    assert 2*norm*hi < 5
    rem = (2*norm)**4 / (24*(1-2*norm*hi/5)) * z[1]
    a, d, u, v = [plus(q, (-rem, rem)) for q in bounds]
    def pair(x, y):
        return plus(plus(x, y), signed_product(z, signed_product(x, y)))

    h, j = pair(a, v), pair(d, u)
    denom = plus((2, 2), signed_product(z, plus(h, j)))
    ratio = over(minus(h, j), denom)
    total = times(scale(2, times(MASS, MASS)), denom)
    return ratio, times(total, total)


def main():
    bounds, r, rows, norm = run(LIMIT)
    print("Weighted norm upper bound", show((norm, norm))[1])
    assert norm < F(28, 1000)
    for key, value in zip(("V", "Z", "p", "lambda2", "C_a", "C_d", "C_u", "C_v",
                           "coefficient"), [V, Z, MASS, coupling(F(2)), *bounds, r]):
        print(key, *show(value))
    assert F("0.0000031907") < r[0] <= r[1] < F("0.0000031915")
    assert envelope(bounds, norm, F(0), F(0))[0] == r
    assert fraction(F(2), False, False)[1] == 1
    assert fraction(F(1, 2), True, False)[1] == 1
    assert fraction(F(1, 2), False, False)[1] < F(1, 10**12)
    for name, heading, data in [("cutoffs", "numerator one_tail r2_lower r2_upper", rows),
                                ("pulse", "abs_s_max r2_lower r2_upper mass_lower mass_upper", [])]:
        if name == "pulse":
            for s in (0, F(1, 100), F(1, 10), F(1, 2), F(1)):
                k, m = envelope(bounds, norm, F(0), s)
                assert k[0] > F("0.0000023") and k[1] < F("0.0000041")
                data.append([str(s), *show(k), *show(m, 25)])
        with open(name+".csv", "w", newline="", encoding="utf8") as out:
            w = csv.writer(out, lineterminator="\n")
            w.writerow(heading.split())
            w.writerows(data)
    print("Pulse bounds passed.")


if __name__ == "__main__":
    main()
