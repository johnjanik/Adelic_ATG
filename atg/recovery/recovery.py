"""Adelic ATG 35. Exact simulation values and finite-grid entropy formulas."""
import argparse
from fractions import Fraction
from math import log, log1p, log2, pi, sin


def packet():
    """Entry (integral position, yes answer) -> probability for each signal."""
    return [{(False, True): Fraction(1, 2), (True, sign): Fraction(1, 2)}
            for sign in [True, False]]


def binary_entropy(x):
    if x in (0, 1):
        return 0.0
    return -x*log2(x) - (1-x)*log1p(-x)/log(2)


def exponent():
    lo, hi = 0., .5
    for _ in range(60):
        x = (lo + hi)/2
        if binary_entropy(x)+x < 1:
            lo = x
        else:
            hi = x
    return (lo + hi)/2


def grid(k, multiple=1.0):
    """Use the integral arm and a uniform prior. Time is in units of pi/log 2."""
    if not 3 <= k <= 50:
        raise ValueError("use a grid level from 3 to 50")
    N = 4**k
    n1, n3 = 2**k, 2**(k+2)
    a, b = 1.5, 2.0
    m = a + 2.**-k

    def jensen(x):
        # Use log1p at both endpoints to limit cancellation.
        return ((1-x)*a*log1p(-x*(b-a)/(a+(b-a)*x))
                + x*b*log1p((1-x)*(b-a)/(a+(b-a)*x))) / log(2)

    scaled = (n1*jensen(1-2/n1) + n3*jensen(2/n3))/m
    off = 4 - 5*2.**-k
    time_signal = 4*sin(multiple*pi*log2(b/a)/2)**2*off
    return dict(cells=N, rank=N+1, algebra=N-n1-n3+(n1*n1+n3*n3)//2,
                rate=log1p(1/N)/log(2),
                posterior=(n1*binary_entropy(2/n1)+n3*binary_entropy(2/n3))/(2*N),
                tilt=scaled/N, scaled=scaled, off=off, time_signal=time_signal)


def allocation(n):
    """Optimal total mass at each subset size, as exact dyadic fractions."""
    if not 1 <= n <= 4096:
        raise ValueError("use a trial count from 1 to 4096")
    total = 1 << n
    left, count = total, 1
    masses = []
    for k in range(n+1):
        spend = min(left, count << k)
        masses.append(Fraction(spend, total))
        left -= spend
        if left == 0:
            break
        count = count * (n-k)//(k+1)
    return masses


def simulate(n):
    """Overlap and error for a binary answer and disjoint reference positions."""
    masses = allocation(n)
    overlap = sum(p / (1 << k) for k, p in enumerate(masses))
    return len(masses)-1, overlap, 1-overlap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    sub.add_parser("packet", help="outcomes for the two signs")
    cells = sub.add_parser("grid", help="rank, entropy and modular time")
    cells.add_argument("k", type=int, help="grid level from 3 to 50")
    cells.add_argument("--time", type=float, default=1., help="multiple of pi/log 2")
    sim = sub.add_parser("simulate", help="exact minimax value")
    sim.add_argument("n", type=int, help="trials from 1 to 4096")
    try:
        args = parser.parse_args()
        if args.mode == "packet":
            for name, law in zip(["Even", "Odd"], packet()):
                print(name)
                for (integral, yes), p in law.items():
                    print("  ", "Integral" if integral else "Nonintegral",
                          "   Yes" if yes else "   No ", p)
        elif args.mode == "grid":
            for name, value in grid(args.k, args.time).items():
                print(f"{name:<15}", value if isinstance(value, int) else f"{value:.12g}")
        else:
            k, overlap, error = simulate(args.n)
            print("Last allocated subset size", k)
            print("Best overlap", overlap)
            print("Minimax error", error)
            print(f"Error as decimal {float(error):.12g}")
            print(f"Limiting overlap exponent {exponent():.12g}")
    except (ValueError, OverflowError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
