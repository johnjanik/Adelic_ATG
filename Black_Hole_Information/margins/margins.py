"""BHI-13. Finite masks and indicator-controlled arithmetic selection."""

import argparse
from functools import lru_cache
from math import exp, fsum, log, log2, log1p, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tolerance"))
from tolerance import menu, primes, table


def masks(q, r, beta=0.05, signal=1):
    """One balanced mask of weight signal/(q+1), plus r equal singleton masks.

    Triangle bound only, exact on either branch separately. No differential
    calibration of the finite coefficients is assumed.
    """
    if q < 5 or q % 2 == 0 or not 1 <= r <= q or signal < 0 or beta < 0:
        raise ValueError("odd q>=5, 1<=r<=q, nonnegative weights")
    if beta + signal / (q + 1) > 1 or beta + signal == 0:
        raise ValueError("infeasible mixture")
    root = sqrt(1 - q**-2)
    single_gap = 1 / (2 * q * q * (1 + root))
    scale = signal + 4 * beta
    saving = 2 * root * beta * (r - 1) / ((q - 1) * scale)
    return dict(
        q=q,
        r=r,
        beta=beta,
        qe=scale,
        balanced_gap=single_gap,
        guaranteed_gap=single_gap + saving,
        scaled_gap=q * (single_gap + saving),
        rank_floor=q * (single_gap + saving) / 32768,
        expansion_bits=log2(2 * r + 3),
    )


def selector(flags, address=0, work=None, undo=False):
    """Ordered star transpositions through arbitrary restored binary flags."""
    flags = tuple(flags)
    dirty = list(work) if work is not None else [0] * len(flags)
    assert len(dirty) == len(flags) and 0 <= address <= len(flags)
    indices = range(len(flags))
    for j in reversed(indices) if undo else indices:
        # Each four-gate group implements its own inverse on all addresses.
        for _ in range(2):
            if dirty[j] and address in (0, j + 1):
                address = j + 1 - address
            dirty[j] ^= flags[j]
    return address, tuple(dirty)


@lru_cache(None)
def scan(j):
    facts = menu(j)
    P, L = facts["P"], facts["labels"]

    def prefix_costs():
        mass = 0.0
        for p in primes(P * P):
            if p > P:
                yield exp(mass)
                mass += log1p(-1 / p)

    # Different economic questions. Early reads stop at the first available prime.
    # The coherent fixed circuit always schedules every prime.
    return dict(
        j=j,
        L=L,
        clean_bits=log2(1 + L),
        full_scan_bits=log2(1 + L * (L + 1) // 2),
        dirty_unsafe_floor=L,
        early_reads=fsum(prefix_costs()),
        fixed_reads=2 * L,
        first_hit=facts["union"],
        random_hit=facts["mean_count"] / L,
        first_prime_hit=facts["one"],
        failure_ratio=facts["union"] * L / facts["mean_count"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", choices=["masks", "scan"])
    parser.add_argument("--q", type=int, default=101)
    parser.add_argument("--r", type=int, default=6)
    parser.add_argument("--beta", type=float, default=0.05)
    parser.add_argument("--depth", type=int, default=4)
    args = parser.parse_args()
    if args.table == "scan":
        table(scan(j) for j in range(1, 7))
    elif args.table == "masks":
        table(
            masks(q, r)
            for q in (11, 31, 101, 1001, 10001, 100001)
            for r in (1, 2, 6, q // 2, q)
        )
    else:
        print(masks(args.q, args.r, args.beta))
        print(scan(args.depth))
