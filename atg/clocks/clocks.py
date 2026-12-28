#!/usr/bin/env python3
"""Conditional modular clocks and finite depth returns for Adelic ATG Note 52."""
import argparse
import math
from fractions import Fraction


def validate(delta, g):
    if not 0 < delta < .5 or not 0 <= g <= 1:
        raise ValueError("Require 0 < delta < 1/2 and 0 <= g <= 1.")


def flip(u, time=1.):
    return math.sin(time * math.atanh(u))**2


def entropy(u):
    # Even part of x log x at x = 1 + u.
    return .5*math.log1p(-u*u) + u*math.atanh(u)


def block(delta=.25, g=0., time=1.):
    """Normalized middle block. The off-diagonal modulus drops from u to g*u."""
    validate(delta, g)
    if not math.isfinite(time) or abs(time) > 1e6:
        raise ValueError("Use finite modular times with absolute value <= 10^6.")
    u = delta**2
    v = g*u
    a, b = flip(u, time), flip(v, time)
    return {"joint flip": a, "reduced flip": b, "return gap": a-b,
            "probability at a single reading": .5,
            "joint parity correlation (real part)": 1-2*a,
            "reduced parity correlation (real part)": 1-2*b,
            "M": (u-v)*(u+v), "loss in nats": entropy(u)-entropy(v)}


def reading(delta=.25, g=0., degrees=180.):
    """Two-level L = diag(1, exp(i*phi)). Both gaps vanish for constant L."""
    validate(delta, g)
    if not 0 <= degrees <= 180:
        raise ValueError("Use a phase between 0 and 180 degrees.")
    u = delta**2
    v = g*u
    ratio = math.sin(math.radians(degrees)/2)**2
    b = (u-v)*(u+v)/(math.sqrt(1-v*v)+math.sqrt(1-u*u))
    k = 2*(u*math.atanh(u)-v*math.atanh(v))
    return {"phase contrast": ratio, "midpoint gap": b*ratio,
            "entropy response gap in nats": k*ratio,
            "unperturbed M": (u-v)*(u+v)}


def midpoint_integral(delta=.25, g=0., degrees=180., window=4, steps=1024):
    """Approximate (5) by Simpson integration. The tail bound excludes quadrature."""
    data = reading(delta, g, degrees)
    if not 0 < window <= 100 or steps < 2 or steps % 2:
        raise ValueError("Use 0 < window <= 100 and a positive even step count.")
    u = delta**2
    h = window/steps

    def value(t):
        return 4*data["phase contrast"]*(flip(u, t)-flip(g*u, t))/math.cosh(math.pi*t)

    approx = h/3*math.fsum((1 if i in (0, steps) else 2+2*(i % 2))*value(i*h)
                           for i in range(steps+1))
    return {"integrated gap": approx, "exact gap": data["midpoint gap"],
            "absolute error": abs(approx-data["midpoint gap"]),
            "tail bound only": 8*math.exp(-math.pi*window)/math.pi}


def grid(mark=Fraction(101, 100), width=.1, delta=.25, g=0.):
    """Single edge under a uniform grid offset, away from a cutoff."""
    if mark <= 1 or not math.isfinite(width) or width <= 0:
        raise ValueError("Use a rational mark > 1 and a positive finite width.")
    gap = block(delta, g)["return gap"]
    shift = math.log1p(float(mark-1))
    visible = min(1., shift/width)
    return {"logarithmic shift": shift, "chance of separation": visible,
            "resolved gap": gap, "average return gap": gap*visible}


def constants(b=.125):
    if not 0 < b <= .125:
        raise ValueError("Require 0 < b <= 1/8 for the return bounds.")
    a = 1/math.sqrt(2)
    d = a*b*b/(1-b)
    r = math.sqrt(10)/6*((1-b)**-3-1)
    e = a*((1-b)**-2-1)
    k = 2*r+2*(b+d)*(a+r)
    return {"limiting relative error bound": 2*r+2*d*(a+r),
            "finite lower coefficient": 1-k-2*e*e,
            "finite upper coefficient": 1+k}


def precision(k=8, n=32):
    """Assume the Note 50 coefficients. Width 1/k, depth cutoff log(n)."""
    if not 1 <= k <= 10**12 or not 2 <= n <= 512:
        raise ValueError("Use 1 <= k <= 10^12 and 2 <= n <= 512.")
    multiple = math.lcm(*range(1, n+1))
    # Sum through n = L_N using L_n >= L_N. Bound the rest by 1/L_N.
    tail = min(1., (math.log((multiple+1)/n)+1)/(multiple*math.log(2)))
    small, far = 1/(1280*k**10), tail/16
    return {"small-shift bound": small, "tail contribution bound": far,
            "sufficient threshold for M (strict)": 20*(small+far),
            "intervals including the tail": math.ceil(k*math.log(n))+1}


def number(text):
    try:
        return float(Fraction(text))
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        raise argparse.ArgumentTypeError("Use a finite decimal or fraction.") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    commands = {"block": block, "reading": reading, "integral": midpoint_integral,
                "grid": grid, "precision": precision, "constants": constants}
    for name in commands:
        p = subs.add_parser(name, help=commands[name].__doc__)
        if name in ("block", "reading", "integral", "grid"):
            p.add_argument("--delta", type=number, default=.25, help="strength (default 1/4)")
            p.add_argument("--g", type=number, default=0., help="mean phase modulus (default 0)")
        if name == "block":
            p.add_argument("--time", type=number, default=1.)
        if name in ("reading", "integral"):
            p.add_argument("--degrees", type=number, default=180.)
        if name == "integral":
            p.add_argument("--window", type=number, default=4.)
        if name == "grid":
            p.add_argument("--mark", type=Fraction, default=Fraction(101, 100))
            p.add_argument("--width", type=number, default=.1)
        if name == "precision":
            p.add_argument("--k", type=int, default=8)
            p.add_argument("--n", type=int, default=32)
        if name == "constants":
            p.add_argument("--b", type=number, default=.125)
    args = vars(parser.parse_args())
    command = args.pop("command")
    try:
        data = commands[command](**args)
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    for key, value in data.items():
        print(f"{key:<40} {value:.12g}")


if __name__ == "__main__":
    main()
