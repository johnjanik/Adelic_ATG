"""Exact finite examples for Adelic ATG 29. Uses only the Python standard library."""
import argparse
from fractions import Fraction
from math import gcd, isqrt


def probe(modulus, residue, step=1):
    """Return the pair (a,b) for the shift a/b in (7)."""
    if modulus < 2 or step < 1:
        raise ValueError("Use modulus >= 2 and step >= 1.")
    d = (residue - 1) % modulus or modulus
    b = 1 + d * modulus * step
    return b + d, b


def agreement(h, k=1):
    """Parity lift at precision h, its limit, and the general bound for k seeds."""
    if h < 1 or k < 1:
        raise ValueError("Use positive precision and at least one seed.")
    return (Fraction(3**h + 1, 2 * 3**h), Fraction(1, 2),
            1 - Fraction(1, 3**(k + 1)))


def parity(data, seed, h):
    """The sign at three on labels modulo 2 times 3**h.

    Negating a label also preserves it modulo two.
    """
    m = 2 * 3**h
    return ((-data if seed % 2 else data) % m, seed % m)


def valuation(x, p, digits):
    """Truncated valuation of a finite input, with v(0) = digits."""
    if not x:
        return digits
    v = 0
    while v < digits and x % p == 0:
        x //= p
        v += 1
    return v


def lift(p, digits, data, *seeds, group="principal"):
    """Return the image modulo p**digits under the local map on pp. 11-12.

    group='principal' is 1+p Z_p, 'deep' is 1+p^2 Z_p and 'sign'
    is {+1,-1} at two. The seeds are part of the output.
    """
    if not 2 <= p or any(p % i == 0 for i in range(2, isqrt(p) + 1)):
        raise ValueError("The base must be prime.")
    if digits < 1 or len(seeds) not in (1, 2):
        raise ValueError("Use positive precision and one or two seed values.")
    if group not in ("principal", "deep", "sign") or (group == "sign" and p != 2):
        raise ValueError("This sign lift is defined only at two.")
    if p == 2 and len(seeds) == 1 and group != "deep":
        raise ValueError("A group nontrivial modulo four needs two seeds.")
    m = p**digits
    y = data % m
    z = tuple(x % m for x in seeds)
    if y == 0:
        return (0, *z)
    n = valuation(y, p, digits)
    i = min(range(len(z)), key=lambda j: valuation(z[j], p, digits))
    t = valuation(z[i], p, digits)

    # Only the low digits enter the data output. An inverse of the unit
    # part at the full modulus is a convenient representative.
    def ratio(top, bottom):
        return top * pow(bottom, -1, m) % m

    def sampler(x):
        if group == "sign":
            return -1 if x % 2 else 1
        return 1 + (p**2 if group == "deep" else p) * x

    if n <= t:
        factor = sampler(ratio(z[0] // p**n, y // p**n))
    elif len(z) == 2:
        u = ratio(z[1 - i] // p**t, z[i] // p**t)
        factor = sampler(u // p)
    else:
        u = ratio(z[0] // p**t, y // p**n)
        factor = sampler(u // p) if group == "deep" else ratio(u % p, u)
    return (y * factor % m, *z)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    action = actions.add_parser("sign", help="agreement with 8/7")
    action.add_argument("h", type=int, help="ternary digits")
    action.add_argument("k", type=int, nargs="?", default=1, help="Haar seeds")
    action = actions.add_parser("probe", help="encode a residue by a near-unit ratio")
    action.add_argument("m", type=int)
    action.add_argument("c", type=int)
    action.add_argument("--step", type=int, default=1)
    action = actions.add_parser("lift", help="evaluate a homogeneous isometry")
    action.add_argument("p", type=int)
    action.add_argument("digits", type=int)
    action.add_argument("y", type=int)
    action.add_argument("seeds", type=int, nargs="+")
    action.add_argument("--group", choices=["principal", "deep", "sign"],
                        default="principal")
    args = parser.parse_args()
    try:
        if args.action == "sign":
            finite, limit, upper = agreement(args.h, args.k)
            print(f"Parity lift at {args.h} ternary digits  {finite}")
            print(f"Optimal full retention of the parity lift  {limit}")
            print(f"Upper bound for any sign lift with {args.k} seed(s)  {upper}")
        elif args.action == "probe":
            a, b = probe(args.m, args.c, args.step)
            print(f"q = {a}/{b}   gcd = {gcd(a, b)}")
            print(f"(a, b) modulo {args.m} = ({a % args.m}, {b % args.m})")
        else:
            result = lift(args.p, args.digits, args.y, *args.seeds, group=args.group)
            print(f"Output modulo {args.p**args.digits}  {result}")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
