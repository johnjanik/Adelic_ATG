"""Adelic ATG Note 40. Finite arithmetic products and prime heat packets."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, exp, floor, fsum, gcd, lcm, log, log1p, pi, sqrt

CAP = 128
LEVELS = [1]
for i in range(1, CAP+1):
    LEVELS.append(lcm(LEVELS[-1], i))
Z = fsum(log1p(1/j)/LEVELS[j] for j in range(1, CAP))


@lru_cache(maxsize=256)
def common_source(*ratios):
    """Integrate all endpoint tests using 1/lambda < CAP at the source."""
    qs = sorted(set(F(q) for q in ratios) | {F(1)})
    if qs[0] <= 0 or qs[-1] >= CAP:
        raise ValueError("Expected positive ratios below the integration cutoff")
    start = max(qs)
    cuts = {F(CAP)}
    for q in qs:
        cuts.update(q*j for j in range(ceil(start/q), ceil(CAP/q)))
    cuts = sorted(cuts)
    # Target indices can exceed the original source cutoff when q < 1.
    levels = list(LEVELS)
    last = int(CAP/qs[0])
    if last > 10000:
        raise ValueError("Ratio too small for this example")
    for j in range(CAP+1, last+1):
        levels.append(lcm(levels[-1], j))
    parts = []
    for lo, hi in zip(cuts, cuts[1:]):
        multiple = 1
        for q in qs:
            need = q.denominator*levels[int(lo/q)]
            multiple = lcm(multiple, need//gcd(need, q.numerator))
        parts.append(float(F(1, multiple))*log1p(float((hi-lo)/lo)))
    return fsum(parts)/Z


def weight(r, q):
    """(mu_q, mu_rq, joint mass, compressed amplitude)."""
    a, b = common_source(q), common_source(r*q)
    joint = common_source(q, r*q)
    return a, b, joint, joint/sqrt(a*b)


def rate(p):
    return fsum(log1p(1/j)/LEVELS[j] for j in range(p, CAP))/Z


@lru_cache(maxsize=16)
def difference(s, prime):
    """Skellam distribution from two identical Poisson probabilities."""
    lam = s*rate(prime)
    # A Poisson tail through this cutoff is bounded by the Chernoff estimate.
    n = ceil(lam + 13*sqrt(lam+1) + 30)
    prob = [exp(-lam)]
    for k in range(1, n+1):
        prob.append(prob[-1]*lam/k)
    law = {}
    for j in range(n+1):
        val = fsum(prob[i]*prob[i+j] for i in range(n+1-j))
        law[j] = law[-j] = val
    return law


def evaluate(s, u=-1, v=1):
    """Two active primes. The ratio is 2^u 3^v. Unit log band is [0,log 2)."""
    if not 1 <= s <= 1024:
        raise ValueError("Use averaging scales between 1 and 1024")
    lp, lq = log(2), log(3)
    px, py = difference(s, 2), difference(s, 3)
    sigma2 = 2*(rate(2)*lp**2+rate(3)*lq**2)
    norm = sqrt(2*pi*sigma2*s)
    # At each exponent of 3 the band has a single exponent of 2.
    amp = {(-floor(j*lq/lp), j): sqrt(w*px.get(-floor(j*lq/lp), 0.))
           for j, w in py.items()}
    mass = fsum(a*a for a in amp.values())
    cross = fsum(a*amp.get((i+u, j+v), 0.) for (i, j), a in amp.items())
    one = cross/mass
    limit = max(0., 1-abs(u*lp+v*lq)/lp)
    sign = -1 if v % 2 else 1
    return norm*mass, one, sign*one, limit, sign*limit


def describe(s, u, v):
    mass, a, b, la, lb = evaluate(s, u, v)
    print(f"{s:4d}   {mass:12.8f}   {a:12.8f}   {b:12.8f}")
    return la, lb


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    pr = sub.add_parser("product", help="Weight at input q for multiplication by r")
    pr.add_argument("r", type=F)
    pr.add_argument("q", type=F)
    for name in ("band", "table"):
        arg = sub.add_parser(name, help="Two-prime profile at r = 2^u 3^v")
        if name == "band":
            arg.add_argument("s", type=int, choices=range(1, 1025), metavar="s")
        arg.add_argument("--u", type=int, default=-1)
        arg.add_argument("--v", type=int, default=1)
    opts = parser.parse_args()
    if opts.mode == "product":
        if any(q < F(1, 32) or q > 32 or q.denominator > 10000
               for q in (opts.q, opts.r*opts.q)):
            parser.error("Choose q and rq in [1/32,32] with denominator <= 10000")
        a, b, joint, coeff = weight(opts.r, opts.q)
        print(f"q = {opts.q}, r = {opts.r}, rq = {opts.r*opts.q}")
        print(f"mu(q) = {a:.12g}, mu(rq) = {b:.12g}, joint = {joint:.12g}")
        print(f"Compressed coefficient = {coeff:.12g}, polar coefficient = 1")
    else:
        if abs(opts.u) > 200 or abs(opts.v) > 200:
            parser.error("Choose exponents of magnitude <= 200")
        print(f"rates at 2, 3 = {rate(2):.12f}, {rate(3):.12f}")
        print("   s    scaled mass    plain overlap   signed overlap")
        for s in ([opts.s] if opts.mode == "band" else (1, 4, 16, 64, 256, 1024)):
            a, b = describe(s, opts.u, opts.v)
        print(f" lim   {log(2):12.8f}   {a:12.8f}   {b:12.8f}")


if __name__ == "__main__":
    main()
