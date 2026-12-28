"""BHI-01. Finite computations for one marked prime. Entropies use nats.

The excitation occupies one of L marked registers with levels {0,1}.
Only register 1 is reweighted, by 2**r. Reading the first j registers
is a choice of nested cuts. The Hamiltonian does not advance j.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from math import atan, cos, exp, fsum, isqrt, log, log1p, pi, sqrt
import sys


def check_cut(slots: int, j: int) -> None:
    if not 0 <= j <= slots or slots < 2:
        raise ValueError("require 2 <= slots and 0 <= cut <= slots")


def excitation_probability(slots: int, j: int, r: int) -> Fraction:
    """Exact mass of the excitation in the first j registers."""
    check_cut(slots, j)
    if j == 0:
        return Fraction()
    first = Fraction(4) ** r
    return (first + j - 1) / (first + slots - 1)


def binary_entropy(prob: Fraction) -> float:
    """Use the smaller probability to keep precision in the thin tail."""
    if not 0 <= prob <= 1:
        raise ValueError("probability must be in [0,1]")
    if prob == 0 or prob == 1:
        return 0.0
    x = float(min(prob, 1 - prob))
    if x == 0:
        return 0.0
    return -x * log(x) - (1 - x) * log1p(-x)


def replica_moment(prob: Fraction, n: int) -> Fraction:
    if n < 1 or not 0 <= prob <= 1:
        raise ValueError("positive replica count and a probability required")
    return prob**n + (1 - prob)**n


@lru_cache(None)
def harmonic(k: int) -> Fraction:
    return sum((Fraction(1, i) for i in range(1, k + 1)), Fraction())


def sector_haar(slots: int, j: int) -> Fraction:
    """Complex Haar mean within the eigenspace for exactly one excitation."""
    check_cut(slots, j)
    return harmonic(slots) - (
        j * harmonic(j) + (slots - j) * harmonic(slots - j)
    ) / slots


def page(slots: int, j: int) -> float:
    """Unrestricted complex Haar mean. Bound the exact harmonic sum at 2**18."""
    check_cut(slots, j)
    if slots > 18:
        raise ValueError("explicit Page summation supports at most 18 slots")
    m = 2 ** min(j, slots - j)
    n = 2**slots // m
    return fsum(1 / i for i in range(n + 1, m * n + 1)) - (m - 1) / (2 * n)


def mirror_pair(r: int, sign: int = 1) -> tuple[float, float]:
    """Optimal coefficient b and worst norm residual for weights 1 and sign * 2**r.

    A = |0><1| on the first register. For the second, in the physical
    basis B = b |0><1|. Orthogonal output components cannot reduce error.
    """
    if sign not in (-1, 1):
        raise ValueError('sign must be +1 or -1')
    a = sign * 2.0**r
    distance = (a - 1) / (sqrt(2) + sqrt(1 + a * a))
    return 1 + sqrt(2) * distance, abs(distance)


def form_mean(primes: tuple[int, ...], beta: int) -> Fraction:
    """Cesaro mean of the normalized, unconnected, full-tower BC form factor."""
    if beta <= 0 or len(set(primes)) != len(primes):
        raise ValueError("a positive integer beta and distinct primes are required")
    out = Fraction(1)
    for p in primes:
        if p < 2 or any(p % i == 0 for i in range(2, isqrt(p) + 1)):
            raise ValueError("only prime bases are supported")
        out *= Fraction(p**beta - 1, p**beta + 1)
    return out


def shell_contrast(shells: int) -> tuple[float, float]:
    """Equal-amplitude and optimal one-step overlap magnitudes."""
    if shells < 1:
        raise ValueError("at least one shell required")
    if shells == 1:
        return 0.0, 0.0
    return 1 - 1/shells, cos(pi/(shells+1))


def mean_return(shells: int, steps: int) -> Fraction:
    """Remove the character phase and average the uniform packet over k=0..K-1.

    At lag k the overlap counts the M-k shared shells until the supports
    separate. A normalized character on the prime orbit has mean one instead.
    """
    if min(shells, steps) < 1:
        raise ValueError("positive shell and sample counts required")
    count = min(shells, steps)
    return Fraction(count * (2*shells-count+1), 2*steps*shells)


def packet_loss(window: float, offset_bound: float = 0.5) -> float:
    """Lower bound on squared norm loss, conditional on a critical-line zero.

    offset_bound bounds the absolute distance of the packet frequency to
    the imaginary part of that zero. Use 1/2 for the nearest integer.
    """
    if window <= 0 or offset_bound < 0:
        raise ValueError("positive log window and nonnegative offset required")
    mass = 2*atan(window)/pi
    return max(0.0, exp(-offset_bound) - (1 - mass))**2 / mass


def table(slots: int, r: int) -> list[list[str | int]]:
    rows = [["cut", "mass", "purity", "entropy_nats", "uniform_nats",
             "sector_haar_nats", "full_page_nats"]]
    for j in range(slots + 1):
        q = excitation_probability(slots, j, r)
        values = (binary_entropy(q), binary_entropy(Fraction(j, slots)),
                  float(sector_haar(slots, j)), page(slots, j))
        rows.append([j, str(q), str(replica_moment(q, 2)),
                     *(f"{v:.10f}" for v in values)])
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slots", type=int, choices=range(2, 19), default=8, metavar="2..18")
    ap.add_argument("--r", type=int, choices=range(-32, 33), default=1, metavar="-32..32")
    ap.add_argument("--csv", action="store_true", help="output the cut table alone")
    args = ap.parse_args()
    rows = table(args.slots, args.r)
    if not args.csv:
        b, err = mirror_pair(args.r)
        print(f"Computation. Two slots, comparison of r = 0 with r = {args.r}.")
        print(f"Computation. Optimal b = {b:.10f}, worst norm error = {err:.10f}.")
        print(f"Computation. Opposite signs at unit weight, error = {mirror_pair(0, -1)[1]:.10f}.")
        print(f"Computation. Three shells, optimal contrast = {shell_contrast(3)[1]:.10f}.")
        print("Computation. Three uniform shells over 100 steps, demodulated mean"
              f" = {mean_return(3, 100)}. Prime-orbit mode mean = 1.")
        print(f"Computation. Squared norm loss lower bound at T = 10, nearest integer"
              f" to a critical zero ordinate = {packet_loss(10):.10f}.")
        print("Computation. Full BC towers at beta = 1, mean K for primes 2 and 3"
              f" = {form_mean((2, 3), 1)}.")
        print(f"Computation. Nested cuts for {args.slots} slots with r = {args.r}.")
    csv.writer(sys.stdout, lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    main()
