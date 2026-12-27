"""Reproduce the arithmetic checks of Adelic ATG, Note 38. Python 3.10+."""
import argparse
from cmath import exp as phase
from fractions import Fraction
from functools import lru_cache
from math import exp, expm1, fsum, gcd, lcm, log, log1p, pi, sin, tau

K = log(4) / tau


def lattice(limit):
    """Primitive points with a/b > 1 and height at most log(limit)."""
    if limit < 2:
        raise ValueError("The height cutoff L must be at least 2")
    for a in range(2, limit + 1):
        for b in range(1, a):
            if gcd(a, b) == 1:
                yield a, b


@lru_cache(maxsize=4)
def atoms(limit):
    points = list(lattice(limit))
    return [(a, b, log(a/b)/tau, (a/b)/(tau*len(points)))
            for a, b in points if a <= 4*b]


def measure(limit):
    window = atoms(limit)
    total = fsum(w for _, _, _, w in window)
    back = fsum(w*b/a for a, b, _, w in window)
    labels = [(1, 0), (0, 1), (1, 1)]
    shares = [fsum(w for a, b, _, w in window if (a % 2, b % 2) == z) / total
              for z in labels]
    return len(window), total, back, shares


def amplitude(limit, z):
    """Forward coefficient at time t = z/K, without dividing by A_L(0)."""
    return sum(w*phase(-1j*tau*z*(k/K)) for _, _, k, w in atoms(limit))


def continuous(z):
    if z == 0:
        return complex(K)
    return K * phase(-1j*pi*z) * sin(pi*z) / (pi*z)


def relative(limit, z):
    return abs(amplitude(limit, z)) / amplitude(limit, 0).real


def source(q, cutoff=120):
    """Source and range using depth cells e^s < cutoff + 1.

    The absolute omitted tail in either unnormalized sum is at most
    (1 + 1/(cutoff+1)) * 2**(-cutoff). Floating-point roundoff is separate.
    """
    a, b = q.numerator, q.denominator
    if not 1 < q <= cutoff:
        raise ValueError("Use 1 < q <= cutoff")
    levels = [1]
    for m in range(1, cutoff+1):
        levels.append(lcm(levels[-1], m))
    norm = fsum(log1p(1/m)/levels[m] for m in range(1, cutoff+1))
    # Subdivide at every integer source depth e^s and target depth e^s/q.
    endpoints = sorted({Fraction(j) for j in range(1, cutoff+2) if j >= q}
                       | {j*q for j in range(1, int((cutoff+1)/q)+1)})
    terms = []
    for u, v in zip(endpoints, endpoints[1:]):
        m, r = int(u), int(u/q)
        need = b * levels[r]
        multiple = lcm(levels[m], need//gcd(a, need))
        terms.append(log1p(float((v-u)/u))/multiple)
    mu = fsum(terms) / norm
    return mu, mu / float(q)


def cuts(a, t):
    if a <= 0:
        raise ValueError("The second cut must be positive")
    return a * exp(-tau*t), -a * expm1(-tau*t)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="cmd", required=True)
    ar = commands.add_parser("arrow", help="Source and range probabilities")
    ar.add_argument("q", type=Fraction, help="A positive reduced ratio, 1 < q <= 60")
    band = commands.add_parser("band", help="Band 1 < q <= 4 at z = t log(4)/(2 pi)")
    band.add_argument("L", type=int)
    band.add_argument("z", type=float, nargs="?", default=24.)
    cut = commands.add_parser("cuts", help="Modular dilation and translation")
    cut.add_argument("a", type=float)
    cut.add_argument("t", type=float)
    args = parser.parse_args()
    if args.cmd == "arrow":
        q = args.q
        if not 1 < q <= 60:
            parser.error("Choose 1 < q <= 60")
        mu, back = source(q, 200)
        print(f"q = {q}    k = {log(q)/tau:.10f}")
        print(f"source = {mu:.12g}    range = {back:.12g}    ratio = {1/q}")
    elif args.cmd == "band":
        if not 2 <= args.L <= 1000:
            parser.error("Choose 2 <= L <= 1000")
        n, total, back, shares = measure(args.L)
        print(f"Band arrows = {n}    K = {K:.10f}    t = {args.z/K:.10f}")
        print(f"Forward mass = {total:.10f}    reverse mass = {back:.10f}")
        print(f"Normalized modulus = {relative(args.L, args.z):.10f}")
        print(f"Continuum modulus = {abs(continuous(args.z))/K:.10f}")
        for mark, share in zip(("10", "01", "11"), shares):
            print(f"Residue {mark}   {share:.10f}")
    else:
        if not args.a > 0 or not -100 <= args.t <= 100:
            parser.error("Choose a > 0 and -100 <= t <= 100")
        moved, shift = cuts(args.a, args.t)
        print(f"Moved cut = {moved:.12g}    modular product translation = {shift:.12g}")
        print("smaller algebra" if args.t < 0 else
              "same algebra" if args.t == 0 else "larger algebra")


if __name__ == "__main__":
    main()
