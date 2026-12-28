"""BHI-02. Complementary pairs in the marked doubling experiment.

Rates are per conditioned two-level record. Dimension counts are exact.
Errors measure the norm of a vector equation, not channel diamond distance.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction
from math import asin, comb, gcd, log, pi, sin, sqrt
import sys


def dimension(n: int) -> int:
    """Logical dimension of one sign in the balanced sector."""
    if n < 2 or n % 2:
        raise ValueError("the balanced codes use a positive even number of sites")
    return comb(n, n//2)//2


def cyclic_dimension(n: int) -> int:
    """Rotation orbits at occupation n/3, by summing fixed words."""
    if n < 3 or n % 3:
        raise ValueError("the cyclic example requires a multiple of three")
    k = n//3
    fixed = 0
    for shift in range(n):
        cycles = gcd(shift, n)
        period = n//cycles
        if k % period == 0:
            fixed += comb(cycles, k//period)
    return fixed//n


def survivor_blocks(n: int, lost: int) -> list[tuple[int, int]]:
    """Pairs (multiplicity, matrix size) for one prescribed erasure region."""
    dimension(n)
    if not 0 < lost < n:
        raise ValueError("erase a nonempty proper set")
    m = n//2
    blocks = []
    for k in range(max(0, lost-m), lost//2+1):
        left, right = comb(lost, k), comb(n-lost, m-k)
        if 2*k == lost:  # Independent local complement signs.
            blocks.extend([(left//2, right//2)]*2)
        else:
            blocks.append((left, right))
    return blocks


def filter_error(a: Fraction) -> Fraction:
    """Sharp worst adjoint-compatible vector error for erasure of site three."""
    if a <= 0:
        raise ValueError("amplitude must be positive")
    return abs(1-a*a)/(1+a*a)


def selection(n: int) -> tuple[float, float, float]:
    """Bias at the periodic preparation and trace distances to a uniform sign code.

    The last two numbers are the exact minimum to the positive target for
    infinite exchangeability and a lower bound for one symmetric extension.
    """
    if n < 4:
        raise ValueError("use even n >= 4")
    d = 2*dimension(n)
    return (float(Fraction(1, 3**n)), (d-2)/(2*(d-1)),
            (5-sqrt(9+16/(n//2+1)))/8)


def rates(n: int) -> tuple[float, float, float, float]:
    """Balanced bits, trace and arithmetic costs, and cyclic arithmetic cost."""
    bits = log(dimension(n))/n
    trace = log(2)-bits
    arithmetic = trace + log(9/8)/2
    cyclic = log(3)-2*log(2)/3 - log(cyclic_dimension(n))/n
    return bits/log(2), trace, arithmetic, cyclic


def collective(triples: int, lost: int = 2) -> tuple[float, float, int, float]:
    """Error upper bound, commutator lower bound, witness power and its error floor.

    Use the first and third sites of one triple in the power test. The first
    bound is for arbitrary loss locations, capped at the trivial distance 2.
    """
    if triples < 2 or triples % 2 or not 2 <= lost < 3*triples:
        raise ValueError("use even L >= 2, with 2 <= lost < 3L")
    t = 1/sqrt(triples)
    theta = 2*asin(sqrt(3)*sin(t)**2/2)
    b = round(pi/(2*t))
    return (min(2.0, min(lost, triples)*2*sin(t/2)),
            2*abs(sin(triples*theta/2)), b, abs(sin(b*t)))


def table():
    yield ["records", "balanced_dim", "cyclic_dim", "bits_per_record",
           "trace_nats", "arithmetic_nats", "cyclic_nats", "pair_error_upper",
           "commutator_lower", "power", "power_error_lower"]
    for n in (6, 12, 24, 60, 120, 600):
        err, comm, power, failure = collective(n//3)
        yield [n, dimension(n), cyclic_dimension(n),
               *(f"{value:.10f}" for value in (*rates(n), err, comm)),
               power, f"{failure:.10f}"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=int, default=12, metavar="N")
    parser.add_argument("--lost", type=int, default=2)
    parser.add_argument("--amplitude", type=Fraction, default=Fraction(2))
    parser.add_argument("--table", action="store_true", help="reproduce rates.csv")
    args = parser.parse_args()
    if args.table:
        csv.writer(sys.stdout, lineterminator="\n").writerows(table())
        return
    n = args.records
    if not 6 <= n <= 1200 or n % 6:
        parser.error("combined examples require N divisible by six from 6 to 1200")
    if not 2 <= args.lost < n or args.amplitude <= 0:
        parser.error("use 2 <= lost < N and a positive amplitude")
    print(f"Computation. With {n} records the two sign codes each have dimension {dimension(n)}.")
    print("Computation. Both recover the whole logical algebra after any one known loss.")
    print(f"Computation. For a fixed loss of {args.lost}, (multiplicity, size) blocks"
          f" are {survivor_blocks(n, args.lost)}.")
    print("Computation. With a filter on site 1 and only site 3 lost, the sharp"
          f" adjoint-compatible error is {filter_error(args.amplitude)}.")
    bits, trace, arith, cyclic = rates(n)
    print(f"Computation. Logical bits per record = {bits:.8f}.")
    print(f"Computation. Costs per conditioned record in nats. Trace {trace:.8f},"
          f" arithmetic {arith:.8f}, cyclic arithmetic {cyclic:.8f}.")
    _, infinite, one = selection(n)
    print(f"Computation. Conditional sign bias of the periodic state = 3^(-{n}).")
    print(f"Computation. Trace distance to the uniform positive code after balancing."
          f" Exchangeable minimum {infinite:.8f}, one extra replica lower bound {one:.8f} (rounded).")
    err, comm, power, floor = collective(n//3, args.lost)
    print(f"Computation. With {n//3} triples, generator error <= {err:.8f},"
          f" commutator >= {comm:.8f} (rounded).")
    print(f"Computation. Losing sites 1 and 3, power {power} has error >= {floor:.8f} (rounded).")


if __name__ == "__main__":
    main()
