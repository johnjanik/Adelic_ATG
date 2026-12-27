"""Exact examples for Adelic ATG 37. Python 3.10+, no dependencies."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import factorial, prod
from typing import Iterator


def counts(fields: int) -> tuple[int, int, int]:
    """Projective record group sizes for the square, shell, and fixed clocks."""
    if fields < 1:
        raise ValueError("Use at least one field")
    return 8**fields*factorial(fields), 2**fields*factorial(fields), 2**fields


def shell_action(a: int, b: int) -> int | None:
    """Return a finite sign, or None when Fourier^a R^b leaves the shell."""
    if a % 2 or (a//2 + b) % 2:
        return None
    return (-1)**(a//2 % 2)


def level(scale: int, offset: int, fields: int) -> Fraction:
    """2^40 times the energy of page 7 with general i and N."""
    if scale < 1 or offset < scale or fields < 1:
        raise ValueError("Require i >= 1, N >= i and s >= 1")
    h = offset + Fraction(1, 4096*scale)
    spectator = Fraction(4097, 4096)
    return 2**40*(h*h+(fields-1)*spectator**2)


def factors(n: int) -> Iterator[int]:
    """Distinct prime divisors."""
    if n < 1:
        raise ValueError("Positive integers only")
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p+2
    if n > 1:
        yield n


def divisors(n: int) -> list[int]:
    result = [1]
    for p in factors(n):
        multiples = []
        power = p
        while n % power == 0:
            multiples.extend([power*d for d in result])
            power *= p
        result.extend(multiples)
    return sorted(result)


def centers(h: int) -> Iterator[tuple[int, int, tuple[int, ...], int]]:
    """Seed labels (p, b, E, denominator) before the global sign and copies.

    Distinct labels need not be distinct points. The compact window is h^-1 F.
    """
    for b in divisors(h):
        for p in factors(b):
            if b % (4 if p == 2 else p):
                continue
            available = sorted(set(factors(h//b))-{p})
            for k in range(len(available)+1):
                for other in combinations(available, k):
                    denominator = b*prod(other)
                    yield p, b, other, denominator
                    yield p, b, tuple(sorted(other+(p,))), denominator


def packet_bounds(moved: bool) -> tuple[Fraction, Fraction, Fraction]:
    """Lower and upper bounds for squared radius, and the finite content."""
    left = Fraction(1) if moved else Fraction(1, 2)
    return left**2, (left+Fraction(1, 16))**2+Fraction(1, 4)**2, Fraction(1, 2)


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="task", required=True)
    group = commands.add_parser("group", help="count projective record actions")
    group.add_argument("s", type=int, help="number of fields")
    energy = commands.add_parser("level", help="exact scaled squared level")
    for arg in ("i", "N", "s"):
        energy.add_argument(arg, type=int)
    window = commands.add_parser("centers", help="ground labels in h^-1 F")
    window.add_argument("h", type=int)
    commands.add_parser("packet", help="two-record exchange in one spin slot")
    args = parser.parse_args()
    try:
        if args.task == "group":
            all_actions, shell, fixed = counts(args.s)
            print(f"All {all_actions}   Shell {shell}   Shell with fixed clocks {fixed}")
        elif args.task == "level":
            result = level(args.i, args.N, args.s)
            print(f"Scaled level {result}   Reduced denominator {result.denominator}")
            print("An active target is necessary." if result.denominator > 1
                  else "The denominator alone is inconclusive.")
        elif args.task == "centers":
            print("p   b   E    denominator")
            total = 0
            for p, b, bits, den in centers(args.h):
                print(p, b, bits, den, sep="   ")
                total += 1
            print(f"{total} seed labels before the global sign and copies")
        else:
            for moved in (False, True):
                lo, hi, c = packet_bounds(moved)
                inside = c**2 <= lo and hi <= (2*c)**2
                outside = hi <= c**2 or lo >= (2*c)**2
                assert inside or outside
                label = "After" if moved else "Before"
                print(f"{label}   {lo} < radius^2 < {hi}   Clock {int(not moved)}"
                      f"   Band {int(inside)}")
    except ValueError as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
