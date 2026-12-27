"""Finite experiments for Adelic ATG 44. Use fractions for all decisions."""
import argparse
from fractions import Fraction
from math import exp, sqrt


def lower(n):
    """Least common product of two distinct signs in an exchangeable n-list."""
    if n < 2:
        raise ValueError("at least two arms are required")
    return Fraction(-1, n if n % 2 else n - 1)


def require_model(a, b):
    if not 0 <= a <= 1 or not 2*a - 1 <= b <= 1:
        raise ValueError("need 0 <= a <= 1 and 2a - 1 <= b <= 1")


def threshold(n, a, b, length=6):
    """Equations (7) to (10) and (21). The square uses a separate finite probe."""
    require_model(a, b)
    if length < 1:
        raise ValueError("the probe must have at least one slot")
    limit = lower(n)
    overlap = Fraction(length - 1, length)
    return {
        "minimum b for n arms": limit,
        "amplitude guaranteeing n arms": (1 + limit) / 2,
        "extends to n arms": b >= limit,
        "extends to all sizes": b >= 0,
        "distance to compatible channels": max(0, -b),
        "largest distance at this amplitude": max(0, 1 - 2*a),
        "required square expectation": n + n*(n - 1)*b*overlap**2,
    }


def extension_mix(n, a, b):
    """Probabilities of the common-sign and sign-class sharing branches, p. 7."""
    require_model(a, b)
    lo = lower(n)
    if b < lo:
        raise ValueError("there is no extension to this size")
    return (b - lo)/(1 - lo), (2*a/(1 + b) if b != -1 else Fraction(0))


def band(L):
    """The two-prime band of Eq. (24), with 2L+1 normalized labels."""
    if L < 1:
        raise ValueError("use L >= 1")
    d = 2*L + 1
    return {"labels": d, "mark difference": 1.5,
            "band difference": 1.5/sqrt(d), "each norm": sqrt(1 + 35/d)/8}


def field(a, norm2=1.0):
    """Equation (19) for a Weyl vector with squared norm norm2."""
    if not 0 <= a <= 1 or not 0 < norm2 <= 100:
        raise ValueError("need 0 <= a <= 1 and 0 < squared norm <= 100")
    return {"field amplitude": a, "twice applied": a*a,
            "output operator norm": exp(-float(1-a*a)*norm2/2),
            "threshold norm": exp(-3*norm2/8),
            "vacuum mean": exp(-norm2/2),
            "guaranteed at all sizes": a >= Fraction(1, 2)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_subparsers(dest="experiment", required=True)
    arms = modes.add_parser("arms", help="test a specific channel in Eq. (7)")
    arms.add_argument("--a", type=Fraction, default=Fraction(1, 8))
    arms.add_argument("--b", type=Fraction, default=Fraction(-3, 4))
    arms.add_argument("--n", type=int, default=3)
    arms.add_argument("--length", type=int, default=6)
    labels = modes.add_parser("band", help="compare the fixed channels of page 8")
    labels.add_argument("--L", type=int, default=40)
    weyl = modes.add_parser("field", help="evaluate the scalar channel in Eq. (19)")
    weyl.add_argument("--a", type=Fraction, default=Fraction(1, 8))
    weyl.add_argument("--norm2", type=float, default=1.0)
    args = cli.parse_args()
    try:
        if args.experiment == "arms":
            answer = threshold(args.n, args.a, args.b, args.length)
        elif args.experiment == "band":
            answer = band(args.L)
        else:
            answer = field(args.a, args.norm2)
    except (ValueError, OverflowError) as error:
        cli.error(str(error))
    for title, value in answer.items():
        print(f"{title:38s} {value}")


if __name__ == "__main__":
    main()
