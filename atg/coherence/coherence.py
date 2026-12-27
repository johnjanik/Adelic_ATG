"""Exact finite measurements for Adelic ATG Note 46. Python 3.10+."""
import argparse
from fractions import Fraction as F
from math import isqrt, prod


def return_probability(moments):
    """Eq. (6), supplied with m_1 through m_d. Do not include m_0."""
    n = len(moments)+1
    return (F(n) + 2*sum((n-k)*F(m) for k, m in enumerate(moments, 1)))/n**2


def local(moments):
    """Exact interval for the identity mass from real consecutive moments.

    Eliminate the Toeplitz matrix by congruence, applying the same row
    operations to the column of ones. A zero pivot in a PSD matrix requires
    the rest of that row to vanish. A nonzero transformed column there
    makes the maximum removable mass zero.
    """
    m = [F(1)]+list(map(F, moments))
    n = len(m)
    table = [[m[abs(i-j)] for j in range(n)] for i in range(n)]
    ones = [F(1)]*n
    inverse = F(0)
    singular = outside = False
    for i in range(n):
        pivot = table[i][i]
        if pivot < 0 or (pivot == 0 and any(table[i][i+1:])):
            raise ValueError("moments do not give a positive semidefinite table")
        if not pivot:
            singular = True
            outside |= (ones[i] != 0)
            continue
        inverse += ones[i]**2/pivot
        for j in range(i+1, n):
            c = table[j][i]/pivot
            ones[j] -= c*ones[i]
            for k in range(i+1, n):
                table[j][k] -= c*table[i][k]
    high = F(0) if outside else 1/inverse
    low = high if singular else F(0)
    return low, high


def combine(intervals, minimum):
    """Separate-prime assumption. The minimum must be independently valid."""
    a = F(minimum)
    if not 0 <= a <= 1:
        raise ValueError("total lower bound must be in [0,1]")
    if any(not 0 <= lo <= hi <= 1 for lo, hi in intervals):
        raise ValueError("invalid local interval")
    ceiling = prod((F(hi) for _, hi in intervals), start=F(1))
    if a > ceiling:
        raise ValueError("total lower bound exceeds product of upper bounds")
    other = a/ceiling if a else F(0)
    return [(max(F(lo), other*hi), F(hi)) for lo, hi in intervals], other


def certificate(d=2, minimum=F(25, 64), error=F(0)):
    """Example on page 10. Error is the absolute radius on every moment."""
    if d < 1 or error < 0:
        raise ValueError("use positive order and nonnegative error")
    upper = min(F(1), (1+d*(F(5, 8)+F(error)))/(d+1))
    rows, tail = combine([(0, upper)]*2, minimum)
    low, high = rows[0]
    return {
        "measured transmission lower": low,
        "measured transmission upper": high,
        "each other transmission lower": tail,
        "measured loss lower": 1-high,
        "measured loss upper": 1-low,
        "clears half at every prime": min(low, tail) >= F(1, 2),
    }


def cutoff(d):
    """For s=5/8 and b=1/8 in (13), t=sqrt(4/7)<4/5."""
    if d < 1:
        raise ValueError("the order must be positive")
    return 1 << (4*d*(d+1)-1).bit_length()


def twin_moment(d, k):
    n = cutoff(d)
    k = abs(k)
    if not k:
        return F(1)
    if k <= d:
        return F(5, 8)
    return F(1, 8) + F(1, 2)*max(0, 1-F(k, n))**2


def pair(d, n):
    """Loss measured by finite returns on the two compatible preparations."""
    if n < 1:
        raise ValueError("the chain needs at least one slot")
    size = cutoff(d)
    first = F(3, 8)*(1-F(1, n))
    # Sum the deviations from the constant tail m_k=1/8.
    correction = sum((n-k)*(twin_moment(d, k)-F(1, 8))
                     for k in range(1, min(n, size)))
    second = F(7, 8)*(1-F(1, n))-2*correction/n**2
    return {
        "first detected loss": first,
        "second detected loss": second,
        "detected difference": second-first,
        "density order": size,
        "true difference": F(1, 2),
    }


def coefficients():
    """Eq. (22). Multipliers from order 256 onward equal 29/64."""
    b = F(29, 64)
    prev, curr = F(1), F(5, 16)
    m = [F(1)]
    for k in range(1, 257):
        m.append(b+(1-b)*(1-F(k, 256))*curr)
        prev, curr = curr, F(5, 8)*curr-prev
    return m


def score(m1, m3, m4):
    return F(63, 40)*(m1-m3)-F(9, 8)*(1-m4)


def witness(arms=21, error=F(0)):
    if arms < 2 or error < 0:
        raise ValueError("use at least two arms and nonnegative error")
    m = coefficients()
    g = score(m[1], m[3], m[4])
    lower = g - F(171, 40)*error
    limit = F(2*(arms**2//4), arms*(arms-1))
    return {
        "score lower": lower,
        "replica ceiling": limit,
        "excess": lower-limit,
        "this test rules out extension": lower > limit,
        "multiplier at exponent 1": m[1],
        "multiplier at exponent 3": m[3],
        "multiplier at exponent 4": m[4],
        "smallest multiplier": min(m),
    }


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def rational_mark(p, k):
    """Least auxiliary prime and a reference signal ratio bound from pp. 13–14."""
    if k < 1 or not prime(p):
        raise ValueError("a prime and a positive exponent are required")
    x = p**k
    r = next(i for i in range(x+1, 2*x) if prime(i))
    # s_(r/x)/s_x >= D_x^2 * (x/r)^6 / 144, and D_x >= 2^x/(x+1).
    gain = 2*x - 2*x.bit_length() - 14
    return {"integer prime power": x, "bounded mark": F(r, x),
            "guaranteed gain in log2 signal, at least": gain}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("local", help="exact moments at consecutive powers of one prime")
    p.add_argument("moments", type=F, nargs="+")
    p = sub.add_parser("certificate", help="two measured primes with readings 5/8")
    p.add_argument("--order", type=int, default=2)
    p.add_argument("--minimum", type=F, default=F(25, 64),
                   help="certified total lower bound, use 0 if unavailable")
    p.add_argument("--error", type=F, default=F(0))
    p = sub.add_parser("pair", help="indistinguishable early readings")
    p.add_argument("--order", type=int, default=4)
    p.add_argument("--slots", type=int, default=32)
    p = sub.add_parser("witness", help="positive multiplier example")
    p.add_argument("--arms", type=int, default=21)
    p.add_argument("--error", type=F, default=F(0))
    p = sub.add_parser("mark", help="arithmetic ratio inside (1,2)")
    p.add_argument("--prime", type=int, default=3)
    p.add_argument("--exponent", type=int, default=4)
    args = parser.parse_args()
    try:
        if args.mode == "local":
            low, high = local(args.moments)
            data = {"finite return": return_probability(args.moments),
                    "minimum loss": 1-high, "maximum loss": 1-low,
                    "minimum transmission": low, "maximum transmission": high}
        elif args.mode == "certificate":
            data = certificate(args.order, args.minimum, args.error)
        elif args.mode == "pair":
            data = pair(args.order, args.slots)
        elif args.mode == "witness":
            data = witness(args.arms, args.error)
        else:
            data = rational_mark(args.prime, args.exponent)
    except ValueError as exc:
        parser.error(str(exc))
    for key, x in data.items():
        dec = f"  ({float(x):.9g})" if isinstance(x, F) else ""
        print(f"{key:<44}{x!s:>16}{dec}")


if __name__ == "__main__":
    main()
