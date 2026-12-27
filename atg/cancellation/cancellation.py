#!/usr/bin/env python3
"""Exact arithmetic experiments in Adelic ATG 49. Python 3.10 or newer."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product


def sign_table(words, classes):
    """Rows use distinct negative words in a single shared pointer."""
    if not 2 <= words <= 256 or not 1 <= classes <= words:
        raise ValueError("use 1 <= classes <= words and 2 <= words <= 256")
    return tuple(tuple(1-2*(i == j) for j in range(words))
                 for i in range(classes))


def block_kernel(table):
    return tuple(tuple(Q(sum(a*b for a, b in zip(left, right)), len(left))
                       for right in table) for left in table)


def blocks(h=3, k=3):
    """2**h pointer words and 2**k equal classes, k <= h."""
    if not 1 <= h <= 16 or not 0 <= k <= h:
        raise ValueError("use 1 <= bits <= 16 and 0 <= class-bits <= bits")
    words, n = 2**h, 2**k
    m = 1-Q(2, words)
    j = 1-Q(4, words)*(1-Q(1, n))
    return {"pointer words": words, "classes": n, "single moment": m,
            "channel identity": 1-Q(1, words), "different classes (if present)": 1-Q(4, words),
            "shared J": j, "fresh": m*m, "pointer identity": 1-Q(n, words),
            "squared leakage": Q(16*(n-1), words**2*n**2)}


def lower(m, b):
    if b == 1 and m == 1:
        return Q(1)
    if not 0 <= b < 1 or not -1 <= m <= 1:
        raise ValueError("use -1 <= moment <= 1 and 0 <= pointer < 1")
    return b+(m-b)**2/(1-b)


def region(a=Q(7, 8), b=Q(1, 2), u=Q(1, 2), law="sign"):
    if not 0 <= b <= a <= 1 or not 0 <= u <= 1:
        raise ValueError("use 0 <= pointer <= atom <= 1 and 0 <= constant <= 1")
    m = 2*a-1 if law == "sign" else a
    low = lower(m, b)
    return {"atom": a, "moment": m, "minimum J": low,
            "shared J": low+u*u*(1-low), "actual pointer": a if u == 1 or a == 1 else b}


def laws():
    """Two different distributions on three signs indexed by number of minuses."""
    return tuple({row: Q(weights[row.count(-1)], 16)
                  for row in product((1, -1), repeat=3)}
                 for weights in ((1, 4, 1, 0), (0, 5, 0, 1)))


def response(law, powers, circle=False):
    """Combine repeated classes first. For a circle phase average integrally."""
    if len(powers) != 3:
        raise ValueError("give a total exponent for each of three classes")
    return sum(weight * (int(k == 0) if circle else 1-2*(k % 2))
               for row, weight in law.items()
               for k in [sum(x for x, y in zip(powers, row) if y < 0)])


def neutral(powers=(1, -1, 0), circle=False):
    left, right = laws()
    same = Q(3, 8)
    j = same+(1-same)*response(left, (1, -1, 0), circle)
    return {"net exponent": sum(powers), "law A": response(left, powers, circle),
            "law B": response(right, powers, circle), "shared J": j,
            "identity A": left[(1, 1, 1)], "identity B": right[(1, 1, 1)]}


def resolution(k=4, m=Q(3, 4)):
    if not 0 <= k <= 20 or not -1 <= m <= 1:
        raise ValueError("use 0 <= class-bits <= 20 and -1 <= moment <= 1")
    n = 2**k
    d = 1-m*m
    return {"classes": n, "shared J": m*m+d/n, "fresh": m*m,
            "squared leakage": d*d*(n-1)/n**2,
            "uniform leakage": d*(1-Q(1, n)) if n > 1 else Q(0),
            "cancellation deficit": d*(1-Q(1, n))}


def main():
    cli = ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(required=True)
    p = sub.add_parser("words", help="one negative word per class")
    p.add_argument("--bits", type=int, default=3)
    p.add_argument("--class-bits", type=int, default=3)
    p.add_argument("--matrix", action="store_true",
                   help="print the shared matrix up to 16 classes and 256 words")
    p.set_defaults(run=lambda o: blocks(o.bits, o.class_bits))
    p = sub.add_parser("range", help="realize a point of the sharp region")
    p.add_argument("--law", choices=["sign", "circle"], default="sign")
    p.add_argument("--atom", type=Q, default=Q(7, 8))
    p.add_argument("--pointer", type=Q, default=Q(1, 2), help="reserved probability b in (9)")
    p.add_argument("--constant", type=Q, default=Q(1, 2),
                   help="fraction u of the invariant unit coordinate in equation (9)")
    p.set_defaults(run=lambda o: region(o.atom, o.pointer, o.constant, o.law))
    p = sub.add_parser("neutral", help="compare two laws at three class totals")
    p.add_argument("powers", nargs=3, type=int, metavar="exponent")
    p.add_argument("--circle", action="store_true",
                   help="use one shared uniform phase on negative entries")
    p.set_defaults(run=lambda o: neutral(o.powers, o.circle))
    p = sub.add_parser("resolution", help="increase the number of orbit classes")
    p.add_argument("--class-bits", type=int, default=4)
    p.add_argument("--moment", type=Q, default=Q(3, 4))
    p.set_defaults(run=lambda o: resolution(o.class_bits, o.moment))
    args = cli.parse_args()
    try:
        report = args.run(args)
        if getattr(args, "matrix", False):
            if args.class_bits > 4 or args.bits > 8:
                raise ValueError("use --matrix with at most four class bits and eight bits")
            for row in block_kernel(sign_table(report["pointer words"], report["classes"])):
                print("  ".join(f"{str(x):>5}" for x in row))
        for key, value in report.items():
            approx = f"  ({float(value):.10g})" if isinstance(value, Q) and value.denominator > 1 else ""
            print(f"{key:36s} {value}{approx}")
    except ValueError as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
