"""BHI-14. Physical probe, indexed reads and nested balance times."""

import argparse
from functools import lru_cache
from itertools import combinations
from math import asin, ceil, comb, exp, expm1, fsum, isqrt, log1p, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "margins"))
import prefix
from tolerance import V, primes, table

GAMMA = 1 / (24 * V**2)
GAP = GAMMA**4 / (1 + sqrt(2)) ** 2


def entropy(eigs):
    vals = eigs[eigs > 0]
    return float(-vals @ np.log(vals))


@lru_cache(None)
def data(q):
    if q not in (5, 7, 9, 11):
        raise ValueError("finite probe calculator supports q=5,7,9,11")
    k = q // 2
    words = list(combinations(range(q), k))
    x = np.array([[int(i in s) for i in range(q)] for s in words])
    d = len(x)
    dist = 2 * (k - x @ x.T)
    omega = GAMMA**dist / d
    vals, vecs = np.linalg.eigh(omega)
    root = (vecs * np.sqrt(vals)) @ vecs.T
    transition = d * root**2
    gap = 1 - np.linalg.eigvalsh(transition)[-2]
    pair = transition[0, x[:, 0] == x[:, k]].sum()
    return x, omega, entropy(vals), transition, float(gap), float(pair)


def probe(q, r, beta=0.05):
    """Ideal sign channel, exact slice diagonalization up to rounding."""
    x, omega, S, _, gap, pair = data(q)
    if not 1 <= r <= q or not 0 <= beta <= 0.5:
        raise ValueError("1<=r<=q and 0<=beta<=1/2 required")
    signs = 1 - 2 * x
    k = q // 2
    basis = np.column_stack(
        [np.ones(len(x)), np.prod(signs[:, :k], axis=1), signs[:, :r]]
    )
    b0 = 1 / (q + 1)
    weights = np.array([1 - b0 - beta, b0] + [beta / r] * r)
    B = basis * np.sqrt(weights)
    gram = B.T @ B / len(x)
    out = omega * (B @ B.T)
    loss = entropy(np.linalg.eigvalsh(out)) - S
    purity = float(np.trace(gram @ gram))
    # Only the identity/singleton ordered pairs in the two-draw lower bound.
    local_floor = 2 * weights[0] * beta * (1 - 1 / q**2) * GAP
    root = sqrt(1 - q**-2)
    margin = 1 / (2 * q * q * (1 + root)) + 2 * root * beta * (r - 1) / (
        (q - 1) * (1 + 4 * beta)
    )
    return dict(
        q=q,
        r=r,
        beta=beta,
        entropy_nats=loss,
        gap=gap,
        pair=pair,
        purity=purity,
        affinity_floor=gap * (1 - purity),
        singleton_floor=local_floor,
        guaranteed_scaled_margin=q * margin,
    )


def block(band):
    """Pad to a square. Count a phase query per iterate and one verification."""
    n = (isqrt(len(band) - 1) + 1) ** 2
    if n == 1:
        return 1, 1, 1.0
    theta = asin(1 / sqrt(n))
    it = round(pi / (4 * theta))
    return n, it + 1, (1 - 1 / n) * sin(2 * it * theta) ** 2


def hit_bound(band):
    n, calls, conditional = block(band)
    miss = exp(fsum(log1p(-1 / p) for p in band))
    one = miss * fsum(1 / (p - 1) for p in band)
    return n, calls, one * conditional


@lru_cache(None)
def access(j):
    if j not in range(1, 7):
        raise ValueError("enumerated depths 1 through 6")
    P = 2**j * (j + 1) ** 2
    band = [p for p in primes(P * P) if p > P]
    n, one_calls, one_floor = hit_bound(band)
    bins = []
    sub = []
    right = 2 * P
    for p in band:
        if p > right:
            if sub:
                bins.append(hit_bound(sub))
            sub = []
            while right < p:
                right *= 2
        sub.append(p)
    if sub:
        bins.append(hit_bound(sub))
    return dict(
        j=j,
        P=P,
        L=len(band),
        on_strip=-expm1(fsum(log1p(-1 / p) for p in band)),
        padded=n,
        one_calls=one_calls,
        one_floor=one_floor,
        bins=len(bins),
        bin_calls=sum(z[1] for z in bins),
        bin_floor=-expm1(fsum(log1p(-z[2]) for z in bins)),
    )


def regular(j):
    """g=2^j, g splits, 2g sites per leaf. No giant words are allocated."""
    if not 1 <= j <= 10:
        raise ValueError("use j=1 through 10")
    g = 2**j
    d = g
    k = 1 + j * (d + 1)
    neutral = k + 1 + 2 * g
    for i in range(d):
        w = k + 1 - i * j
        neutral += g * w + (g - 1) * (2 * w + 1)
    # Total log dimension minus log2 central slice size is at most this.
    slack = neutral + 1 + k + 1
    h = 1
    while g**h < 2 * slack:
        h += 1
    windows = d // h
    return dict(
        j=j,
        g=g,
        log2_n=k,
        levels=d,
        neutral=neutral,
        slack_upper=slack,
        stride=h,
        windows=windows,
        visits_per_site_floor=windows * (1 - slack / g**h),
        visits_per_site_upper=4 + 3 * 8288 + 2 * d * (3 + 3 * 8288),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--table", choices=["probe", "access", "nested"])
    p.add_argument("--q", type=int, default=9)
    p.add_argument("--r", type=int, default=3)
    p.add_argument("--beta", type=float, default=0.05)
    p.add_argument("--j", type=int, default=5)
    args = p.parse_args()
    if args.table == "probe":
        table(
            probe(q, r, b)
            for q in (5, 7, 9, 11)
            for r in (2, 3, 5)
            for b in (0.01, 0.05, 0.1)
        )
    elif args.table == "access":
        table(access(j) for j in range(1, 7))
    elif args.table == "nested":
        table(regular(j) for j in range(1, 11))
    else:
        print(probe(args.q, args.r, args.beta))
        print(access(args.j))
        print(regular(args.j))
