#!/usr/bin/env python3
"""Arithmetic references and phase comparison. Pure Python, no external dependencies."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
import math


def cost(u):
    return 2*u*math.atanh(u)


@lru_cache(maxsize=1)
def arithmetic():
    """Floating point values for display. See certificate() for rational enclosures."""
    L, terms = 1, []
    for j in range(1, 120):
        L = math.lcm(L, j)
        terms.append((math.log1p(1/j)/L, 1/(j*(j+1)*L)))
    V = math.fsum(t[1] for t in terms)
    Z = math.fsum(t[0] for t in terms)
    Z2 = math.fsum(t[0] for t in terms[1:])
    u = (1/(24*V**2))**4
    w = math.log(2)/(4*Z2)
    f = (1-(1-2*w)**4)/2
    nu = (Z2**2/(2*Z**2))**2
    return {"full amplitude": u, "arm crossing": w, "changed probability": f,
            "unchanged probability": 1-f, "edge mass": nu,
            "measured joint per success": f*cost(u),
            "reference sector mass": (9/math.pi**2)**2/1024*(math.log(1.5)/Z)**4,
            "isolated sector changed probability": (1-(1-math.log(2)/math.log(1.5))**4)/2}


def log_bounds(j, count=20):
    """Rational lower and upper bounds on log(1 + 1/j)."""
    t = Q(1, 2*j+1)
    partial = sum(2*t**(2*k+1)/(2*k+1) for k in range(count))
    error = 2*t**(2*count+1)/((2*count+1)*(1-t*t))
    return partial, partial+error


def certificate():
    """Verify outward enclosures and the final inequalities without floating point."""
    N = 32
    L, V = 1, Q(0)
    zlo, zhi = [Q(0)]*5, [Q(0)]*5
    for j in range(1, N+1):
        L = math.lcm(L, j)
        V += Q(1, j*(j+1)*L)
        low, high = log_bounds(j)
        for k in range(1, min(j, 4)+1):
            zlo[k] += low/L
            zhi[k] += high/L
    for k in range(1, 5):
        zhi[k] += Q(2, 2**N)
    b = lambda v: 1/(24*v*v)**4
    assert Q(".0001737") < b(V+Q(1, (N+1)*L)) <= b(V) < Q(".000174")
    vmin = lambda k: (zlo[k]/zhi[1])**4/k**2
    vmax = lambda k: (zhi[k]/zlo[1])**4/k**2
    assert Q(".001634") < vmin(2) <= vmax(2) < Q(".001635")
    assert vmax(3) < Q(".000004") and vmax(4) < Q(".000000027")
    log2lo, log2hi = log_bounds(1)
    wlo, whi = log2lo/(4*zhi[2]), log2hi/(4*zlo[2])
    f = lambda w: (1-(1-2*w)**4)/2
    assert Q(1, 2) < wlo < whi < 1
    assert Q(".49777") < f(whi) <= f(wlo) < Q(".49778")

    # Continue with the coarser bounds printed in the paper.
    mark = Q(".000174")
    D = Q(1, 4**8)+Q(1, 7*4**7)
    P = 1+Q(1, 6**4)+D
    assert P < Q("1.0008")
    beta, delta = Q(".000349"), Q(".000000009")
    assert 2*mark*P*(1+P/6**4) < beta and 2*mark*D < delta
    tail = (Q(".000004")/6**8+Q(1, 36**8)
            + (1+Q(2, 6**8))*(Q(1, 20**8)+Q(1, 5**16)+Q(1, 15*5**15)))/2
    assert tail < Q("3e-11")
    assert Q(".001634")*Q(".49777") > Q(".00081")
    ratio = (1-Q(".49778")-2*Q("2.7e-8")/Q(".001634"))/Q(".49778")
    assert ratio > Q("1.008")
    t = Q("3e-11")/Q(".00081")
    joint = (1+t)/(1-beta**2)
    assert ratio > joint
    reuse = 1/((1+delta)*joint)
    reset = Q(1, 2)*(1+t*(1+delta)/(1-beta**2))
    assert reuse > Q(".9999998") and reset < Q(".50000002")
    return {"reference mass ratio lower": ratio, "joint over leading upper": joint,
            "reused rate fraction lower": reuse, "reset rate fraction upper": reset}


def counts(u=None, error=.01):
    if u is None:
        u = arithmetic()["full amplitude"]
    if not 1e-12 <= u <= .5 or not 1e-12 <= error < .5:
        raise ValueError("Use 1e-12 <= amplitude <= 1/2 and 1e-12 <= error < 1/2.")
    return {"necessary count": math.ceil(math.log(4*error*(1-error))/math.log1p(-u*u)),
            "sufficient count": math.ceil(-2*math.log(error)/u**2)}


def competition(delta=1/8):
    """Page 14. Return coefficients relative to C(u) in one successful measurement."""
    if not 0 <= delta <= .5:
        raise ValueError("Use a negative unit fraction in [0,1/2].")
    f = arithmetic()["changed probability"]
    other = 2*delta*(1-delta)
    return {"joint coefficient": f, "other orientation": other,
            "reduced coefficient": min(f, other), "fraction recovered": min(1., other/f)}


def binomial(n, p):
    """Distribution of n independent signs with plus probability p."""
    if n == 0:
        return [1.]
    mode = math.floor((n+1)*p)
    w = [0.]*(n+1)
    w[mode] = 1.
    for j in range(mode, 0, -1):
        w[j-1] = w[j]*j*(1-p)/((n-j+1)*p)
    for j in range(mode, n):
        w[j+1] = w[j]*(n-j)*p/((j+1)*(1-p))
    total = math.fsum(w)
    return [v/total for v in w]


def logcosh(x):
    if abs(x) < .5:
        return math.log1p(2*math.sinh(x/2)**2)
    return abs(x) + math.log1p(math.exp(-2*abs(x))) - math.log(2)


def sector(n=64, u=.25, f=None):
    """Two-level records, observed iid types, one fair sign reused n times."""
    if f is None:
        f = arithmetic()["isolated sector changed probability"]
    if not 1 <= n <= 100000 or not 0 <= f <= 1 or not 0 <= u <= .5:
        raise ValueError("Use 1 to 100000 trials, amplitude in [0,1/2] and fraction in [0,1].")
    a = math.atanh(u)
    left = binomial(n, (1+u)/2)
    right = binomial(n, (1+abs(1-2*f)*u)/2)
    s = math.fsum((p-q)*logcosh(a*(2*k-n)) for k, (p, q) in enumerate(zip(left, right)))
    c = cost(u)
    rate = 0. if n == 1 or f in (0., 1.) else max(0., s/n)
    return {"joint per trial": f*c, "reduced per trial": rate,
            "limit per trial": min(f, 1-f)*c, "fresh per trial": 0.}


def number(s):
    try:
        return float(Q(s))
    except (OverflowError, ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError("Use a fraction or decimal.") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("arithmetic", help="Original coefficients and marks")
    commands.add_parser("certificate", help="Check the rational bounds (run without -O)")
    p = commands.add_parser("sector", help="Finite rates with random observed reference types")
    p.add_argument("--trials", type=int, default=64)
    p.add_argument("--amplitude", type=number, default=.25)
    p.add_argument("--fraction", type=number, help="Override the page 6 changed probability")
    p = commands.add_parser("competition", help="The two possible orientations")
    p.add_argument("--delta", type=number, default=.125)
    p = commands.add_parser("counts", help="Usable pairs to read one common sign")
    p.add_argument("--amplitude", type=number)
    p.add_argument("--error", type=number, default=.01)
    args = parser.parse_args()
    try:
        if args.command == "arithmetic":
            results = arithmetic()
        elif args.command == "certificate":
            if not __debug__:
                parser.error("Certificate requires assertions. Run without -O.")
            results = certificate()
            print("All exact rational inequalities passed. Decimals below are rounded.")
        elif args.command == "sector":
            results = sector(args.trials, args.amplitude, args.fraction)
        elif args.command == "competition":
            results = competition(args.delta)
        else:
            results = counts(args.amplitude, args.error)
    except ValueError as exc:
        parser.error(str(exc))
    for label, value in results.items():
        print(f"{label:40} {float(value):.13g}")


if __name__ == "__main__":
    main()
