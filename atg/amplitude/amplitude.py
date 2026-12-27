"""Finite examples and bounds for Adelic ATG Note 45. Python 3.10+."""
import argparse
from fractions import Fraction as F


def band(L):
    """Moments on one label for each exponent from -L to L, Eq. (22)."""
    if L < 4 or L % 4:
        raise ValueError("L must be a positive multiple of 4")
    d = 2*L + 1
    return {
        "labels": d,
        "common mean": F(d+3, 4*d),
        "quarter squared deviation": F(9, 16*d),
        "projection squared deviation": F(3, 16) + F(3, 8*d),
    }


def height(r, n, k):
    """Calibrated column (1, 2^-r) and its diagonal at accuracy 2^-k."""
    if min(r, n, k) < 1:
        raise ValueError("r, n and k must be positive integers")
    j = min(n, (k-1)//r)
    # On this diagonal the entry-optimal truncation of (23) is also
    # an admissible joint matrix in (11). Its height improves (12)'s upper bound.
    return {
        "field amplitude": F(1, 2**r),
        "exact diagonal height in bits": r*n,
        "minimum total entry height for the column": r*j,
        "operator lower bound with errors": max(0, min(r*n, k-r-2)),
        "operator upper bound with errors": r*j,
    }


def remainder(a, bits):
    """Minimum squared deviation allowed by the grid bound (15)."""
    if bits < 0 or not 0 <= a <= 1:
        raise ValueError("use bits >= 0 and an amplitude in [0, 1]")
    h = F(1, 2**bits)
    b = (a//h)*h
    return (a-b)*(b+h-a)


def multiplier(arms, k, sign):
    """The two examples (17) and (19) are named by the size of their test."""
    if sign not in (-1, 1):
        raise ValueError("sign must be 1 or -1")
    j = abs(k)
    if arms == 10:
        if j == 0:
            return F(1)
        return F(sign if j == 1 else 1, 8)
    if arms == 3:
        if j == 0:
            return F(1)
        magnitude = F(1, 128) + F(3, 4)*max(0, F(8-j, 8))**2
        return magnitude*(sign if j < 8 and j % 2 else 1)
    raise ValueError("choose the 3-arm or 10-arm example")


def replica(arms, length, sign):
    """A negative expectation of X*X precludes extension. See Eq. (18)."""
    if length < 1:
        raise ValueError("the probe must have at least one slot")
    b = multiplier(arms, 1, sign)
    value = arms + arms*(arms-1)*b*F(length-1, length)**2
    return {
        "field amplitude": multiplier(arms, 8, sign),
        "multiplier at three": b,
        "required expectation of a square": value,
        "exact diagonal bits per copy": 8 if arms == 3 else 3,
        "this probe rules out extension": value < 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("band", help="two-prime band in [2,4)")
    p.add_argument("--L", type=int, default=40)
    p = sub.add_parser("height", help="height of a calibrated column and a diagonal")
    for name, default in (("r", 2), ("n", 8), ("k", 21)):
        p.add_argument("--"+name, type=int, default=default)
    p = sub.add_parser("remainder", help="lower bound on squared residual norm")
    p.add_argument("--a", type=F, default=F(1, 4))
    p.add_argument("--bits", type=int, default=1)
    p = sub.add_parser("replica", help="obstruction to replica extension")
    p.add_argument("--arms", type=int, choices=[3, 10], default=3)
    p.add_argument("--length", type=int)
    p.add_argument("--sign", choices=["plus", "minus"], default="minus")
    args = parser.parse_args()
    try:
        if args.mode == "height":
            data = height(args.r, args.n, args.k)
        elif args.mode == "band":
            data = band(args.L)
        elif args.mode == "remainder":
            data = {"squared norm lower bound": remainder(args.a, args.bits)}
        else:
            length = args.length
            if length is None:
                length = 16 if args.arms == 3 else 20
            data = replica(args.arms, length, 1 if args.sign == "plus" else -1)
    except ValueError as error:
        parser.error(str(error))
    for label, x in data.items():
        decimal = f"  ({float(x):.9g})" if isinstance(x, F) else ""
        print(f"{label:<42} {x!s:>12}{decimal}")


if __name__ == "__main__":
    main()
