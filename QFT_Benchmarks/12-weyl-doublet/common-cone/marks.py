"""Aggregate the original window coefficients, with outward rational errors."""
from math import comb, factorial, gcd
import csv
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as F
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from series import LAMBDA, R, integral, log, coupling, v3, V

N = 320
D = 10**16


def order(a, p):
    k = 0
    while a % p == 0:
        k += 1
        a //= p
    return k


def factor_bounds(q):
    # 0 <= x < 2.4, enclose sin(x) at a slightly smaller rational x0.
    # Degree 23 alternating partial sum is below the value at x0.
    x0 = int(log(R, False)*log(q, False)*D)
    assert 0 <= x0 < 24*D//10
    xhi = log(R)*log(q)
    assert xhi*D-x0 < 2
    partial = sum((-1)**j*(x0**(2*j+1)//(D**(2*j)*factorial(2*j)))//(2*j+1)
                  for j in range(12))
    # Integer rounding error < 12, sine input error < 2 and next term < 10.
    si0 = max(0, partial-14)
    si1 = partial+24
    lo, hi = coupling(q)
    return int(2*lo*si0/LAMBDA[1]), int(2*hi*si1/LAMBDA[0])+1


def main():
    assert F(24, 10)**25*D/factorial(25) < 10
    buckets = defaultdict(lambda: [0, 0])
    vals = [(0, 0, 0, 0)] + [(order(i, 2), v3(i), order(i, 5), order(i, 7))
                              for i in range(1, N+1)]
    for a in range(2, N+1):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            j, k, l, m = (u-v for u, v in zip(vals[a], vals[b]))
            sig = (j+k+m+1) % 3-1
            pair = buckets[k, l, sig, (j+k) % 2]
            lo, hi = factor_bounds(F(a, b))
            pair[0] += lo
            pair[1] += hi
        integral.cache_clear()
    assert sum(hi-lo for lo, hi in buckets.values()) < 10**5
    with open("marks.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["v3", "v5", "charge", "parity", "lo_units", "hi_units"])
        out.writerows([*key, *buckets[key]] for key in sorted(buckets))
    print("cutoff, buckets, denominator", N, len(buckets), D)


if __name__ == "__main__":
    main()
