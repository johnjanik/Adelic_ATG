"""Adelic ATG Note 39. Normalized overlaps and finite arithmetic averages."""
import argparse
from fractions import Fraction
from itertools import product
from math import floor, gcd, log2, sqrt


def vp(n, p=3):
    """p-adic valuation of a positive integer."""
    if n <= 0 or p < 2:
        raise ValueError("Expected n > 0 and p >= 2")
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def factors(n):
    if n < 1:
        raise ValueError("Expected a positive integer")
    p = 2
    while p*p <= n:
        if n % p == 0:
            e = vp(n, p)
            yield p, e
            n //= p**e
        p += 1 if p == 2 else 2
    if n > 1:
        yield n, 1


def cancellation(n):
    """Law of gcd(A,b) gcd(B,a) at n = A*B. Exact probabilities."""
    law = {1: Fraction(1)}
    for p, e in factors(n):
        tail = [Fraction(1)] + [Fraction(1, (p+1)*p**(i-1))
                                for i in range(1, e+1)] + [Fraction(0)]
        law = {d*p**i: weight*(tail[i]-tail[i+1])
               for d, weight in law.items() for i in range(e+1)}
    return law


def survival(r):
    """Height-packet survival factor on q >= 1 and rq >= 1."""
    a, b = r.numerator, r.denominator
    mean = sum(prob * min(a*a, d*d) for d, prob in cancellation(a*b).items())
    return float(mean/a) / sqrt(a*b)


def overlaps(r):
    if r <= 0:
        raise ValueError("Expected a positive ratio")
    a, b = r.numerator, r.denominator
    box = max(0., 1.-abs(log2(r)))
    parity = (vp(a)-vp(b)) % 2
    return (box*survival(r), box, -box if parity else box,
            0. if parity else box)


def distances(r):
    return tuple(sqrt(max(0., 2.-2.*overlap)) for overlap in overlaps(r))


def ratio(j):
    return Fraction(9*j+3, 9*j+2)


def band(L):
    """Labels in 1 <= q < 2 of height at most L."""
    if L < 1:
        raise ValueError("L must be positive")
    for a in range(1, L+1):
        for b in range(a//2+1, a+1):
            if gcd(a, b) == 1:
                yield a, b


def finite(r, L):
    """Norm-one height packet, overlap with the exact shift S_r."""
    A, B = r.numerator, r.denominator
    total = kept = 0.
    count = survivors = 0
    for a, b in band(L):
        count += 1
        total += a/b
        top, base = a*A, b*B
        if base <= top < 2*base and top <= L*gcd(top, base):
            survivors += 1
            kept += a/b
    return count, survivors, sqrt(r)*kept/total


def box_parameters(m):
    # R is the least power of four >= m^2.
    R = 1 << (2*(m-1).bit_length())
    primes = [p for p in range(3, m+1, 2) if all(p % q for q in range(2, p))]
    return R, primes


def box(m):
    R, primes = box_parameters(m)
    if R**len(primes) > 500_000:
        raise ValueError("Enumeration capped at 500000 columns")
    E = tuple(range(-R//2, 0)) + tuple(range(1, R//2+1))
    for v in product(E, repeat=len(primes)):
        alpha = sum(a*log2(p) for a, p in zip(v, primes))
        yield v, alpha


def box_overlap(m, r):
    """Exact support comparison for the box unit band, using rational labels."""
    R, primes = box_parameters(m)
    support = set()
    for nu, alpha in box(m):
        q = Fraction(2)**(-floor(alpha))
        for p, a in zip(primes, nu):
            q *= Fraction(p)**a
        assert 1 <= q < 2
        support.add(q)
    assert len(support) == R**len(primes)
    return Fraction(sum(r*q in support for q in support), len(support))


def selected(m, level):
    if level < 1:
        raise ValueError("level must be positive")
    for nu, alpha in box(m):
        j = -round(alpha)
        if abs(j+alpha) < 2.**(-level-1):
            yield j, nu


def average(m, level):
    R, primes = box_parameters(m)
    labels = list(selected(m, level))
    rank = len({j for j, _ in labels})
    weight = Fraction(2**level, R**len(primes))
    return labels, rank, weight


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest="cmd", required=True)
    sh = cmd.add_parser("shift", help="Compare one translate of the unit log band")
    sh.add_argument("r", type=Fraction)
    sh.add_argument("--height", type=int, default=128)
    av = cmd.add_parser("average", help="Terms and two-site rank of Q(m,l)")
    av.add_argument("m", type=int, choices=range(3, 9))
    av.add_argument("level", type=int, choices=range(1, 13))
    cmd.add_parser("table", help="Reproduce page 21")
    args = parser.parse_args()
    if args.cmd == "table":
        print("j     x(r)        height      box         signed      bit")
        for j in [1, 4, 16, 64, 256, 1024]:
            r = ratio(j)
            print(f"{j:<5} {log2(r):.8f}  "+"  ".join(f"{v:.8f}" for v in distances(r)))
    elif args.cmd == "shift":
        if not (0 < args.r and max(args.r.numerator, args.r.denominator) <= 10**7):
            parser.error("Choose a positive ratio with numerator and denominator <= 10^7")
        if not 1 <= args.height <= 2500:
            parser.error("Choose 1 <= height <= 2500")
        r = args.r
        n, kept, val = finite(r, args.height)
        print(f"r = {r}, log2(r) = {log2(r):.10f}, survival = {survival(r):.10f}")
        print(f"Finite labels = {n}, surviving labels = {kept}, overlap = {val:.10f}")
        for name, c, d in zip(("Height", "Box", "Signed box", "Local bit"),
                              overlaps(r), distances(r)):
            print(f"{name:11}  limiting overlap {c: .9f}  distance {d:.9f}")
    else:
        labels, rank, weight = average(args.m, args.level)
        print("Active odd primes", box_parameters(args.m)[1])
        print(f"Terms = {len(labels)}, weight = {weight}, mass = {weight*len(labels)}")
        print(f"Rank = {rank}", f"Cost = {log2(rank):.8f} bits" if rank else
              "Zero coefficient matrix")
        print("First pairs", labels[:12])


if __name__ == "__main__":
    main()
