"""BHI-11. Finite mask spectra, low-prime invariants and greedy collisions."""

from fractions import Fraction
from math import comb, fsum, gcd, isqrt, log, pi, sqrt
import argparse
import csv
import sys


def spectrum(q):
    """Eigenvalues of the average of all k-mask projections, per copy."""
    if q < 5 or q % 2 == 0:
        raise ValueError("use odd q >= 5")
    k = q // 2
    d = comb(q, k)
    for i in range(k + 1):
        m = comb(q, i) - (comb(q, i - 1) if i else 0)
        nu = Fraction(i * (q + 1 - i), k * (k + 1))
        coeff = (1 << i) * comb(k - i, (k - i) // 2)
        yield m, nu, Fraction(coeff * coeff, d * d)


def positive_root(blocks):
    # One positive eigenvalue of zz* minus its permutation average.
    rows = [(float(m * w), float(w)) for m, w in blocks if w]
    lo = 0.0
    hi = fsum(p for p, _ in rows)
    for _ in range(65):
        t = (lo + hi) / 2
        if fsum(p / (t + a) for p, a in rows) > 1:
            lo = t
        else:
            hi = t
    return (lo + hi) / 2


def mask(q, beta=None):
    if beta is None:
        beta = 1 / q
    if not 0 < beta < 1:
        raise ValueError("beta must be between zero and one")
    levels = list(spectrum(q))
    e = beta * (q + 1) / q
    dG = beta * positive_root((m, w) for m, nu, w in levels)
    dK = beta * positive_root((m, w * nu) for m, nu, w in levels)
    crossing = beta * sqrt(1 - 1 / q**2)
    return dict(
        q=q,
        beta=beta,
        energy=e,
        scaled_return=q * 2 * (1 - beta) * e,
        trace_G=dG,
        trace_K=dK,
        G_over_e=dG / e,
        K_over_e=dK / e,
        swap_over_e=crossing * (q + 1) / (2 * q * e),
        scaled_line=crossing * q * q / (q - 1),
    )


def primes(B):
    return [p for p in range(2, B + 1) if all(p % k for k in range(2, isqrt(p) + 1))]


def angular(B, lam, y):
    """Positive integral representative of a finite coordinate, exact ratio and unit."""
    if y < 1:
        raise ValueError("use positive integer y")
    n = 1
    for p in primes(B):
        while y % p == 0:
            n *= p
            y //= p
    return n, Fraction(lam, n), y % 8


def transport(B, lam, y, a, b):
    if a <= 0 or b <= 0 or gcd(a, b) != 1 or y % b:
        raise ValueError("require integral image and reduced positive arrow")
    after = lam * Fraction(a, b)
    if not min(lam, after) > Fraction(1, 2) or max(lam, after) > 1:
        raise ValueError("both points must be in the head")
    return angular(B, lam, y), angular(B, after, y * a // b)


def cutoff(B, C=1):
    if B < 16 or C <= 0:
        raise ValueError("use B>=16 and C>0")
    moment = fsum(log(p) / (p - 1) for p in primes(B))
    theta = min(1, C / (1 + 18 * log(B)))
    return dict(
        B=B,
        mean_log_n=moment,
        plateau_fraction_lower=1 - moment / (15 * log(B)),
        angle=theta,
        pointer_lower=theta / (6 * sqrt(2) * pi),
        high_error_upper=2 * theta * sqrt(2 / B),
    )


PAIRS = ((0, 1), (2, 3), (4, 5))
AB = tuple((a, b) for a in (0, 1) for b in (2, 3))
BC = tuple((a, b) for a in (2, 3) for b in (4, 5))


def greedy(word, edges):
    bits = list(word)
    frozen = set()
    for i, j in edges:
        if i not in frozen and j not in frozen and bits[i] != bits[j]:
            bits[i], bits[j] = bits[j], bits[i]
            frozen.update((i, j))
    return "".join(bits)


def collision(cross):
    """Two distinct inputs yielding a common output on a path of three pairs."""
    for link, word in [(AB, "001101"), (BC, "010011")]:
        i, j = next(t for t in cross if t in link)
        if (i ^ 1, j ^ 1) not in cross:
            out = greedy(word, PAIRS + cross)
            return word, greedy(out, PAIRS), out
    return "110000", "000011", "001100"


def table(rows):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    for j, row in enumerate(rows):
        if j == 0:
            writer.writerow(row.keys())
        writer.writerow(
            [format(x, ".12g") if isinstance(x, float) else x for x in row.values()]
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=int, default=13)
    parser.add_argument("--B", type=int, default=32)
    parser.add_argument("--table", choices=["masks", "cutoffs"])
    args = parser.parse_args()
    if args.table == "masks":
        table(mask(q) for q in range(5, 52, 2))
    elif args.table == "cutoffs":
        table(cutoff(2**j) for j in range(4, 17))
    else:
        print(mask(args.q))
        print(cutoff(args.B))
        print("5/3 at (9/16, 33)", transport(args.B, Fraction(9, 16), 33, 5, 3))
        for seq in [((0, 2), (2, 4)), AB + BC]:
            print(collision(seq))
