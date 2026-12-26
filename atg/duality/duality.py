"""Finite Fourier windows and translation tests for Adelic ATG, Note 31."""

import argparse
from cmath import exp
from fractions import Fraction as F
from math import isqrt, log, pi, sin


def window(length, b):
    """Character sum on the subgroup of order length inside Z/(length^2)."""
    if not 1 <= length <= 64 or b < 1 or length % b:
        raise ValueError("Use 1 <= L <= 64 and a positive divisor b of L.")
    size = length**2
    frequencies = range(0, size, length // b)
    # Sum by differences. No residue comparison is used in this calculation.
    by_diff = [sum(exp(2j*pi*((k*d) % length)/length) for k in frequencies) / size
               for d in range(length)]
    return [[by_diff[(i-j) % length] for j in range(length)]
            for i in range(length)]


def probe(a, b, fields):
    """Reduced denominator, relative support volume and real factor bound."""
    if min(a, b, fields) < 1:
        raise ValueError("Use positive arguments.")
    q = F(a, b)
    lower = 0.0
    if q < 2:
        t = pi*float(q/4)
        lower = (sin(t)/t if t else 1.0)**fields
    return q, F(1, q.denominator**fields), lower


def digit_swap(z, p, h):
    """Swap digits h, h+1 of a ratio on the unit cylinder 1+pZ_p."""
    if z % p != 1:
        return z
    place = p**(h-1)
    lo, hi = z // place % p, z // (place*p) % p
    return z + (hi-lo)*place*(1-p)


def digits(p, h):
    if p < 2 or p > 1000000 or any(p % i == 0 for i in range(2, isqrt(p)+1)):
        raise ValueError("Use a prime up to 1000000.")
    if not 2 <= h <= 128:
        raise ValueError("Use a first digit h between 2 and 128.")
    for shift in (0, -1):
        z = (1+shift, 1+p**h+shift)
        output = tuple(digit_swap(u, p, h) for u in z)
        diff = abs(output[0]-output[1])
        first = 1
        while diff and diff % p == 0:
            first += 1
            diff //= p
        yield shift, z, output, first, 1/(1+first*log(p))


def sign():
    """Exact moments of the change rate at three. See Note 31, page 17."""
    # Conditional on i>=1, P(i=l)=2/3^l, l>=1.
    first, second = (F(2, 3**(k+1)-1) for k in (1, 2))
    mixed, both, c = F(4, 9), F(1, 9), F(4, 9)
    mean = mixed*(1-2*first)/9 + both*(1-2*c*first)
    square = (mixed*(1-4*first+4*second)/81
              + both*(1-4*c*first+c*c*(2*second+2*first**2)))
    change = 2*(mean-square)
    return mean, square, change, 9*change


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for name, args, description in [
            ("window", "L b", "Show the support of the finite Fourier kernel."),
            ("probe", "a b s", "Test the rational scale a/b in s fields."),
            ("digits", "p h", "Swap digits h and h+1 on a p-adic unit cylinder."),
            ("sign", "", "Evaluate the ternary sign defect.")]:
        cmd = commands.add_parser(name, help=description)
        for arg in args.split():
            cmd.add_argument(arg, type=int)
    args = parser.parse_args()
    try:
        if args.action == "window":
            matrix = window(args.L, args.b)
            error = max(abs(z - (args.b/args.L if (i-j) % args.b == 0 else 0))
                        for i, row in enumerate(matrix) for j, z in enumerate(row))
            print(f"{args.L*args.b} frequencies out of {args.L**2}")
            for row in matrix:
                print(" ".join("#" if abs(z) > 1e-10 else "." for z in row))
            print(f"Rank {args.b}, nonzero value {F(args.b, args.L)}")
            print(f"Maximum absolute error {error:.3g}")
        elif args.action == "probe":
            q, support, lower = probe(args.a, args.b, args.s)
            print(f"Scale {q}, comparison modulo {q.denominator}")
            print(f"Support probability {support}")
            print(f"Real factor modulus lower bound {lower:.9g}")
        elif args.action == "digits":
            print(f"Data fixed at one, matched at all other primes. p = {args.p}")
            for shift, z, output, first, dist in digits(args.p, args.h):
                print(f"Seed shift {shift:+d}   {z} -> {output}")
                print(f"First differing digit {first}, distance {dist:.9g}")
        else:
            mean, square, change, defect = sign()
            print(f"Agreement mean {mean}, second moment {square}")
            print(f"Changed verdict {change} ({float(change):.6%})")
            print(f"Normalized squared commutator {defect} ({float(defect):.9g})")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
