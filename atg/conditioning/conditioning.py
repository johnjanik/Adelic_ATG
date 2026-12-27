"""Adelic ATG 36. Logarithmic bands, a packet at two and a nonlinear arrow test."""
from argparse import ArgumentParser
from fractions import Fraction
from math import cos, log2, log1p, log, pi, sin


def displacement(c, d):
    """Logarithm of the output/input content ratio, keeping small gaps."""
    if c <= 0 or d <= 0:
        raise ValueError("contents must be positive")
    q = Fraction(d)/Fraction(c)
    if Fraction(1, 2) <= q <= 2:
        return log1p(float(q-1))/log(2)
    return log2(q.numerator) - log2(q.denominator)


def leakage(c, d):
    return min(1., abs(displacement(c, d)))


def packet(angle=0., reference=1.):
    """Quadratic law for (1,1,exp(i angle),exp(i angle))/2 in degrees."""
    if not 0 <= reference <= 1:
        raise ValueError("the reference probability must be between zero and one")
    band = (1+cos(angle*pi/180))/2
    a = 1+reference/2
    return band, (band+reference)/2, sin(pi*log2((a+.5)/a)/2)


def check_modulus(m):
    if m < 2 or m & (m-1):
        raise ValueError("use a power of two, at least two")


def phi(v, m):
    """The valuation rule on a pair of residues modulo a power of two."""
    check_modulus(m)
    y, z = (x % m for x in v)
    if y and (y & -y) == (z & -z):
        y = -y % m
    return y, z


def arrow(m, x=(1, 0), y=(1, 1)):
    def dot(u, v):
        return sum(a*b for a, b in zip(u, v)) % m
    check_modulus(m)
    return dot(x, y), dot(phi(x, m), phi(y, m))


def main():
    parser = ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    band = sub.add_parser("band", help="fraction of the real annulus lost")
    band.add_argument("c", type=Fraction)
    band.add_argument("d", type=Fraction)
    wave = sub.add_parser("packet", help="two signs or a specified relative phase")
    wave.add_argument("--angle", type=float, help="degrees")
    wave.add_argument("--reference", type=float, default=1.)
    dilation = sub.add_parser("arrow", help="compare the pairing on two residue vectors")
    dilation.add_argument("modulus", type=int)
    dilation.add_argument("--x", nargs=2, type=int, default=(1, 0))
    dilation.add_argument("--y", nargs=2, type=int, default=(1, 1))
    args = parser.parse_args()
    try:
        if args.mode == "band":
            u = displacement(args.c, args.d)
            e = leakage(args.c, args.d)
            print(f"Log displacement {u:.12g}   overlap {1-e:.12g}   leakage {e:.12g}")
        elif args.mode == "packet":
            for angle in ([0, 180] if args.angle is None else [args.angle]):
                p, q, w = packet(angle, args.reference)
                print(f"Phase {angle:g} degrees   band {p:.10g}   paired yes {q:.10g}")
            print(f"Modular matrix element between disjoint supports {w:.10g}")
        else:
            m = args.modulus
            a, b = arrow(m, args.x, args.y)
            print("Images", phi(args.x, m), phi(args.y, m))
            print(f"Pairing modulo {m}   before {a}   after {b}")
            print("Same phase" if a == b else "Different phases")
    except (ValueError, OverflowError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
