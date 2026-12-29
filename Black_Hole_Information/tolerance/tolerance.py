"""BHI-12. Finite swap ratios and high-prime selectors. Standard library."""

import argparse
import csv
import sys
from functools import lru_cache
from math import ceil, exp, expm1, fsum, isqrt, log, log1p, log2, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stability"))
from stability import V


def swaps(q, margin=0.0, rank=2):
    """Exact ideal masks with qe=1. No claim of a finite differential cap here."""
    if q < 5 or q % 2 == 0 or not 0 <= margin <= 0.5 or rank < 1:
        raise ValueError("odd q>=5, 0<=margin<=1/2 and rank>=1 required")
    k = q // 2
    h = min(k, max(1, ceil(margin * log(log(q)) ** 2)))
    dh = 4 * h * (q - h) / (q * (q - 1))
    p = (q + 1) / (2 * q)
    b0 = (1 - 2 * margin) / (q + 1)
    b1 = 2 * margin / (q * dh)
    single = 2 * p * b0
    symmetric = b1 * dh
    r = p * (1 - (1 - 2 * b0 - symmetric) ** 2) + (1 - p) * (1 - (1 - symmetric) ** 2)
    return dict(
        q=q,
        margin=margin,
        h=h,
        beta_mask=b0,
        beta_symmetric=b1,
        energy=single + symmetric,
        scaled_return=q * r,
        swap_ratio=p * b0 * sqrt(1 - q**-2) / (single + symmetric),
        limit=0.5 - margin,
        bell_two=(3 - q) / (q * (q - 1)),
        information_error=15 * sqrt(2 * (log(16) + 2 * log(rank)) / (q - 1)),
    )


def primes(n):
    flags = bytearray(b"\x01") * (n + 1)
    flags[:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if flags[i]:
            flags[i * i : n + 1 : i] = bytes((n - i * i) // i + 1)
    return (i for i in range(2, n + 1) if flags[i])


@lru_cache(None)
def menu(j):
    """Numerical domain calculation. The asymptotic proof uses all j."""
    if not 1 <= j <= 6:
        raise ValueError("sample menu table uses j=1,...,6")
    M = 2**j
    P = M * (j + 1) ** 2
    band = [p for p in primes(P * P) if p > P]
    rate = fsum(1 / p for p in band)
    second = rate + rate * rate - fsum(1 / (p * p) for p in band)
    hit = -expm1(fsum(log1p(-1 / p) for p in band))
    # Below 1/P the Haar volume is less than 1/(P*lcm(1,...,P)).
    # Evaluate the exact series through r=80 as in BHI-09.
    from math import lcm

    m = 1
    volume = 0
    for z in range(1, min(P, 81)):
        m = lcm(m, z)
        volume += 1 / (z * (z + 1) * m)
    strip = (volume - M / P) / V
    return dict(
        j=j,
        P=P,
        first=band[0],
        labels=len(band),
        address_bits=len(band).bit_length(),
        conditional_hit=hit,
        strip=strip,
        union=hit * strip,
        one=strip / band[0],
        mean_count=strip * rate,
        second_count=strip * second,
        column_norm=sqrt(len(band)),
        gain=2 / sqrt(hit),
    )


def sampling(j, cap=1.0, epsilon=0.1, risk=0.05):
    """Conservative certificate with the strip error. Trials only when the bias fits."""
    if cap <= 0 or epsilon <= 0 or not 0 < risk < 1:
        raise ValueError("positive cap and target, risk in (0,1)")
    z = menu(j)
    P = z["P"]
    bias = sqrt(2) * (
        2 * cap / (1 + log(P))
        + cap / (1 + (j + 2) * log(2))
        + 2 * sqrt((2**j + 1) / (P * V))
    )
    excess = max(0, epsilon - bias)
    rate = z["conditional_hit"] * excess**2 / 8
    return dict(
        z,
        bias=bias,
        alarm_floor=rate,
        trials=ceil(log(1 / risk) / rate) if rate else None,
    )


def table(rows):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    for j, row in enumerate(rows):
        if not j:
            writer.writerow(row.keys())
        writer.writerow(
            [format(x, ".12g") if isinstance(x, float) else x for x in row.values()]
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", choices=["swaps", "menus"])
    parser.add_argument("--q", type=int, default=33)
    parser.add_argument("--margin", type=float, default=0.0)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--epsilon", type=float, default=0.1)
    args = parser.parse_args()
    if args.table == "swaps":
        table(
            swaps(q, m)
            for q in (5, 9, 17, 33, 65, 129, 257)
            for m in (0, 0.125, 0.25, 0.375, 0.5)
        )
    elif args.table == "menus":
        table(menu(j) for j in range(1, 7))
    else:
        print(swaps(args.q, args.margin))
        print(sampling(args.depth, epsilon=args.epsilon))
