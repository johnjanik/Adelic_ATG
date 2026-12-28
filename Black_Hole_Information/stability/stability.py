"""BHI-09. Pointer costs, conditional spectral losses and reversible schedules."""

from __future__ import annotations

import argparse
import csv
from fractions import Fraction
from math import atanh, exp, fsum, lcm, log, log1p, lgamma, sqrt
from pathlib import Path
import sys


def volume():
    m, terms = 1, []
    for r in range(1, 81):
        m = lcm(m, r)
        terms.append(1 / (r * (r + 1) * m))
    return fsum(terms)


V = volume()
GAMMA = 1 / (24 * V * V)
RATE = ((1 + GAMMA) * log1p(GAMMA) + (1 - GAMMA) * log1p(-GAMMA)) / 2
SPEED = 2 * atanh(GAMMA)
PEAK = (1 - GAMMA) / 2


def pointer(j=0):
    """Negative on the unit class 1 mod 8 at valuation j, positive elsewhere."""
    if j < 0:
        raise ValueError("negative depth")
    odd = 1 + log(2) * (j + 3)
    return {
        "lip_floor": 2 * odd,
        "external_differential": 0.0,
        "head_fraction": 1 / (V * 2 ** (j + 2)),
        "pair_loss_on_shell": 3 / 4,
        "test_floor_at_zero": 1 / sqrt(60 * V) if j == 0 else None,
    }


def primes(lo, hi):
    return [p for p in range(max(3,lo|1),hi+1,2) if all(p%k for k in range(3, int(sqrt(p))+1,2))]


def cover(j, cutoff, tail_power):
    """Number of labelled tests and an upper bound on the missed mass."""
    if j < 1 or tail_power < 1:
        raise ValueError("positive depths required")
    m = 1 << j
    pp = primes(2 * m + 1, cutoff)
    counts = sum((p << tail_power) // m for p in pp)
    miss = exp(fsum(log1p(-1 / p) for p in pp))
    return counts, min(1, 2 ** (-tail_power) / V + miss)


def arrow(p, j, lam):
    """Map a point with p-divisible finite coordinate to the first shell."""
    if not (0 < lam <= 1 and p > 2 * (1 << j)):
        raise ValueError("outside domain")
    m = 1 << j
    a = 1 + int(Fraction(p, 2 * m) / lam)
    return Fraction(m * a, p)


def logchoose(q, k):
    return lgamma(q + 1) - lgamma(q - k + 1) - lgamma(k + 1)


def spectral(q, g=GAMMA):
    """Return log ranks relative to d and log density eigenvalues relative to trace.
    Successive ratios are used so neither huge binomials nor tiny powers are formed.
    """
    if q < 3 or not q % 2 or not 0 < g < 1:
        raise ValueError("use odd q >=3 and 0 < g < 1")
    k = q // 2
    logd = logchoose(q, k)
    loss = log1p(-g * g)
    a = 1 + g * g
    r = a
    integ = 0.0
    data = []
    for t in range(k + 1):
        i = k - t
        logb = i * loss + integ + log((r + 1 - g * g) / 2)
        logr = logchoose(q, i) - logd + log((q + 1 - 2 * i) / (q + 1 - i))
        data.append((logr, logb))
        integ += log(r)
        r = ((2 * t + 3) * a - (t + 1) * (1 - g * g) ** 2 / r) / (t + 2)
    return data[::-1]


def logsum(values):
    values = list(values)
    peak = max(values)
    return peak + log(fsum(exp(v - peak) for v in values))


def hiding(q, cut=None, g=GAMMA):
    if cut is None:
        cut = min(q//2-1,int(q * (0.5 - g / 4)))
    if not 0 <= cut < q // 2:
        raise ValueError("cut must be below the last degree")
    data = spectral(q, g)
    lp = logchoose(q, cut) - logchoose(q, q // 2)
    lrest = logsum(a for a, _ in data[cut + 1 :])
    lt = logsum(a + b for a, b in data[cut + 1 :])
    p = exp(lp)
    loss = fsum(exp(a + b) * (b - lt + lrest) for a, b in data[cut + 1 :])
    return dict(
        q=q,
        cut=cut,
        rank_fraction=p,
        probe_tail=exp(lt),
        word_error_ceiling=min(1.0, 3 * p),
        arrow_deficit_floor=max(0.0, 1 - p - 4 * p / exp(lrest)),
        loss_nats=max(0.0, loss),
    )


def clipped(q, logcap, g=GAMMA):
    data = spectral(q, g)
    weights = [exp(a + min(logcap, b)) for a, b in data]
    mass = fsum(weights)
    k = q // 2
    near = (
        fsum(w * (1 - i * (q + 1 - i) / (k * (k + 1))) for i, w in enumerate(weights))
        / mass
    )
    return mass, near


def table():
    for q in (31, 63, 127, 255, 511, 1023, 2047, 4095, 8191, 16383):
        v = hiding(q)
        if q == 31:
            yield list(v)
        yield [v["q"], v["cut"]] + [format(x, ".12g") for x in list(v.values())[2:]]


def circuits():
    out = {}
    with Path(__file__).with_name("gates.csv").open() as f:
        for row in csv.DictReader(f):
            n, m = int(row["sites"]), int(row["neutral"])
            steps = out.setdefault((n, m), [])
            if int(row["visit"]) != len(steps) + 1:
                raise ValueError("out of order")
            steps.append(
                (int(row["site"]) - 1, tuple(map(int, row["outputs"].split())))
            )
    return out


def replay(word, m, steps):
    bits = list(map(int, word))
    n = len(bits)
    memory = 0
    sign = (-1) ** (n // 2 + 1)
    seen = set()
    for visit, (i, gate) in enumerate(steps, 1):
        if i not in seen:
            sign *= 1 - 2 * bits[i]
            seen.add(i)
        memory, bits[i] = divmod(gate[2 * memory + bits[i]], 2)
        yield visit, i + 1, "".join(map(str, bits)), memory // m, memory % m, sign


def histories():
    yield [
        "sites",
        "neutral_states",
        "input",
        "visit",
        "site",
        "word",
        "charge",
        "neutral",
        "phase",
    ]
    for (n, m), steps in circuits().items():
        for x in range(1 << n):
            if abs(x.bit_count() - n // 2) <= 1:
                word = format(x, f"0{n}b")
                for row in replay(word, m, steps):
                    yield [n, m, word, *row]


def omit_pair(bits, i, j):
    """Apply a balanced complement on the other sites, then swap the pair."""
    a = list(bits)
    if 2 * (sum(a) - a[i] - a[j]) == len(a) - 2:
        a = [x if k in (i, j) else 1 - x for k, x in enumerate(a)]
    a[i], a[j] = a[j], a[i]
    return tuple(a)


def matching(bits):
    a = tuple(bits)
    for i in range(0, len(a), 2):
        a = omit_pair(a, i, i + 1)
    return a


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--q", type=int, default=8191)
    p.add_argument("--cut", type=int)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--table", action="store_true")
    group.add_argument("--histories", action="store_true")
    a = p.parse_args()
    if a.table or a.histories:
        csv.writer(sys.stdout, lineterminator="\n").writerows(
            table() if a.table else histories()
        )
        return
    print("Computation. Residue phase", pointer())
    print("Computation. Exponential rate", RATE)
    print("Computation. Hidden part", hiding(a.q, a.cut))
    print("Computation. Clipped mass and coefficient", clipped(a.q, a.q * RATE))
    for (n, m), schedule in circuits().items():
        word = "01" * (n // 2)
        print(
            "Computation.",
            m,
            "neutral states",
            word,
            list(replay(word, m, schedule))[-1],
        )


if __name__ == "__main__":
    main()
