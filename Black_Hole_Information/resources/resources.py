"""BHI-10. Spectral costs, one-arrow certificates and reversible control.
Python 3.10+. Reuse the stable log-domain spectral calculation of BHI-09.
"""

import argparse
import csv
from fractions import Fraction
from itertools import count
from math import comb, fsum, isqrt, lcm, log, log2, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stability"))
import stability as previous


def prices(q):
    z = previous.hiding(q)
    r, t = z["rank_fraction"], z["probe_tail"]
    d = comb(q, q // 2)
    ans = dict(
        q=q,
        cut=z["cut"],
        rank_fraction=r,
        tail=t,
        probe_distance_max=min(1.0, sqrt(t * (2 - t))),
        choi_distance_max=sqrt(r * (3 - 3 * r + r * r)),
        env_bits_lower=log2(d + 1) if r < 0.5 else None,
        single_bits_upper=log2(q),
        single_scaled_raw_floor=max(0.0, 4 - 4 * q * sqrt(r)),
    )
    return ans


def packing(q, h=None):
    """Label packing on actual residues and the averaged phase parameter.
    Small examples with m²+1 < 12 V need a larger m for the real tent.
    """
    if q < 3 or not q % 2:
        raise ValueError("odd q>=3")
    if h is None:
        h = min(q // 2, 1 + int(log(log(q)) ** 2))
    if not 1 <= h <= q // 2:
        raise ValueError("invalid weight")
    b = 2 * comb(q, h)
    B = M = 1
    while M < b:
        B += 1
        M = lcm(M, B)
    used = (M // b) * b
    # Floor of sqrt(alpha h), raised to 3 for the finite real tent if needed.
    m = max(3, isqrt(used * h // M))
    beta = Fraction(used, M * (1 + m * m))
    delta = Fraction(4 * h * (q - h), q * (q - 1))
    return dict(
        q=q,
        h=h,
        labels=b,
        precision=B,
        modulus=M,
        active=used / M,
        m=m,
        beta=float(beta),
        ideal_scaled_raw=float(q * beta * delta),
        ideal_scaled_return=float(q * (1 - (1 - beta * delta) ** 2)),
    )


def prime(p):
    return p == 2 or (p > 2 and p % 2 and all(p % d for d in range(3, isqrt(p) + 1, 2)))


def transport(j):
    """Choose the first eligible prime. Small examples use trial division."""
    if not 1 <= j <= 32:
        raise ValueError("j must be between 1 and 32 in this calculator")
    m = 1 << j
    p = next(i for i in count(m * (j + 1) ** 4 + 1, 2) if prime(i))
    return m * (p // m + 1), p


def certificate(j, C=1.0, err=0.0):
    if min(C, err) < 0:
        raise ValueError("negative norm")
    a, p = transport(j)
    edit = 2 * C / (1 + log(p))
    target = C / (1 + (j + 2) * log(2))
    edge = 2 * sqrt((a - p) / (a * previous.V))
    gain = sqrt(2 * p)
    return dict(
        j=j,
        a=a,
        p=p,
        height=log(a),
        edit=edit,
        rotation=target,
        edge=edge,
        amplification=gain,
        zeta_bound=fsum([edit, target, edge, gain * err]),
    )


def star(word):
    """Balance-only program with one bit, using h controlled crossings.
    Temporary scratch for the guard is returned before each crossing.
    """
    n = len(word)
    k = n // 2
    if n < 6 or n % 2 or word.count("1") != k:
        raise ValueError("balanced word required")
    for j in range(1, k + 1):
        guard = len(set(word[:j])) == 1
        mixed = word[0] != word[j]
        if guard and mixed:
            word = complement(word)
        assert guard == (len(set(word[:j])) == 1)
        yield j + 1, int(guard), int(mixed), word


def complement(word):
    return word.translate(str.maketrans("01", "10"))


def live(word):
    """A,B,A,B program. No auxiliary scratch while reading the control bit."""
    n = len(word)
    k = n // 2
    if n < 6 or n % 2 or word.count("1") != k or k % 3 == 0:
        raise ValueError("use a balanced word with weight not divisible by 3")
    b = 1
    for j in range(1, n):
        for op in "ABAB" if k % 3 == 1 else "BABA":
            if op == "A":
                b ^= int(word[0])
            elif b and word[0] != word[j]:
                word = complement(word)
            yield j + 1, op, word, b
    b ^= int(word[0]) ^ 1
    yield 0, "clear", word, b


def circuit():
    with (HERE / "gates.csv").open() as f:
        rows = list(csv.DictReader(f))
    return int(rows[0]["neutral"]), [
        (int(r["site"]) - 1, tuple(map(int, r["outputs"].split()))) for r in rows
    ]


def examples():
    yield ["input", "visit", "site", "word", "charge", "neutral", "optional_sign"]
    m, steps = circuit()
    for word in ["01010101", "00001111", "00111000"]:
        for row in previous.replay(word, m, steps):
            yield [word, *row]


def table(rows):
    rows = list(rows)
    yield list(rows[0])
    for row in rows:
        yield [
            "" if x is None else format(x, ".12g") if isinstance(x, float) else x
            for x in row.values()
        ]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--q", type=int, default=8191)
    p.add_argument("--depth", type=int, default=16)
    p.add_argument("--word", default="01010101")
    p.add_argument("--table", choices=["costs", "packing", "arrows", "histories"])
    a = p.parse_args()
    if a.table:
        if a.table == "costs":
            rows = table(prices(2**i - 1) for i in range(8, 15))
        elif a.table == "packing":
            rows = table(
                packing(2**i - 1) for i in (8, 10, 12, 13, 14, 20, 30, 50, 100, 200)
            )
        elif a.table == "arrows":
            rows = table(certificate(i) for i in range(1, 33))
        else:
            rows = examples()
        csv.writer(sys.stdout, lineterminator="\n").writerows(rows)
    else:
        print("Computation. Spectral prices", prices(a.q))
        print("Computation. Packed controls", packing(a.q))
        print("Computation. One arrow", certificate(a.depth))
        print("Computation. Guarded decisions", list(star(a.word)))
        print("Computation. Live bit", list(live(a.word))[-1])


if __name__ == "__main__":
    main()
