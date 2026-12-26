"""Arithmetic measurements on replicas. Adelic ATG 34, Python 3.10+."""
import argparse
from fractions import Fraction
from math import comb, log, log1p, prod


def settings(n, error):
    """The shared uniform threshold on the noisy local calibration of (1)."""
    e = Fraction(error)
    if n < 1 or not 0 <= e <= Fraction(1, 2):
        raise ValueError("use n >= 1 and an error in [0, 1/2]")
    fair = (1 - 2*e) / 2**n
    return [fair + (e if k in (0, n) else 0) for k in range(n+1)]


def disagreement(error):
    """Two-trial probability of opposite settings."""
    return 2 * settings(2, error)[1]


def block_ranks(n, block, binary=False):
    """Rank of the full readout and excess logarithmic rank per trial."""
    if n < 1 or not 1 <= block <= n:
        raise ValueError("use n >= 1 and 1 <= block <= n")
    N, m, t = (64, 2, 1) if binary else (64, 7, 6)
    sizes = [block] * (n//block) + ([n % block] if n % block else [])
    rank = prod(N**l + m**l - t**l for l in sizes)
    # Form the difference with integers first, to keep small gains visible.
    gain = sum(log1p((m**l-t**l)/N**l) / log(2) for l in sizes)
    return sizes, rank, gain/n


def paired(inside, reference=Fraction(1, 4)):
    """Recorded yes/no probabilities of (15) and the reconstructed yes value."""
    p, q = Fraction(inside), Fraction(reference)
    if not (0 <= p <= 1 and 0 <= q <= 1):
        raise ValueError("use probabilities in [0, 1]")
    k = (p+q)/2
    return k, 1-k, 2*k-q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    control = commands.add_parser("settings", help="law of noisy settings")
    control.add_argument("n", type=int, help="number of records")
    control.add_argument("error", help="conditional error probability, e.g. 1/4")
    blocks = commands.add_parser("ranks", help="one fair bit per block")
    blocks.add_argument("n", type=int, help="number of trials")
    blocks.add_argument("block", type=int, help="maximum block length")
    blocks.add_argument("--binary", action="store_true", help="use the ball only")
    commands.add_parser("paired", help="the 64-cell paired probability table")
    args = parser.parse_args()
    try:
        if args.mode == "settings":
            n, e = args.n, Fraction(args.error)
            rows = settings(n, e)
            print("ones      per word      total probability")
            for k, p in enumerate(rows):
                print(f"{k:4} {str(p):>13} {str(comb(n,k)*p):>20}")
            print("Two-trial disagreement", disagreement(e))
        elif args.mode == "ranks":
            sizes, rank, gain = block_ranks(args.n, args.block, args.binary)
            print("Block lengths", *sizes)
            print("Reference rank", 64**args.n)
            print("Readout rank", rank)
            print(f"Log rank gain per trial {gain:.10g} bits")
        else:
            for trial, p in [("Even", 1), ("Odd", 0)]:
                inside, outside, recovered = paired(p)
                print(f"{trial:<6} Inside {inside}   Outside {outside}   Recovered {recovered}")
    except (ValueError, OverflowError, ZeroDivisionError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
