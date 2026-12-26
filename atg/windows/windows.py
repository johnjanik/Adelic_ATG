"""Rational windows, relative phases and Haar concentrations. Adelic ATG 32."""

import argparse
from fractions import Fraction as F
from math import cos, isfinite, log2, radians, sin


def phase(rotation, angle, fields=2):
    """Output masses of the order-three and order-five packets, and concentration."""
    if not all(map(isfinite, (rotation, angle))):
        raise ValueError("Use finite angles in degrees.")
    a = radians(rotation % 360)
    theta = radians(angle % 360)
    first = (1-sin(2*a)*cos(theta))/2
    second = 1-first
    energy = first**2/(3**fields-1) + second**2/(5**fields-1)
    return first, second, energy


def ball(a, b, fields):
    """The image of (a/b)G in (1/b)G / aG after multiplication by b."""
    if min(a, b) < 1 or not 2 <= fields <= 32:
        raise ValueError("Use positive a, b and 2 to 32 fields.")
    q = F(a, b)
    a, b = q.numerator, q.denominator
    return q, a*b, b**fields, a**fields


def sphere(j):
    """Return (Haar volume, Fourier mass, normalized contribution) at three."""
    if j < 1:
        raise ValueError("The first outer sphere is j = 1.")
    volume = 8*9**(j-1)
    mass = F(5, 6) if j == 1 else F(1, 3**j)
    return volume, mass, 8*mass**2/volume


def sign(count):
    """Concentration ratio for a ternary sign truncation plus its exact tail."""
    if not 1 <= count <= 64:
        raise ValueError("Use 1 to 64 outer spheres.")
    head = sum(sphere(j)[2] for j in range(1, count+1))
    tail = sphere(count+1)[2]*F(81, 80)
    return head, tail, 1/(head+tail)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    ph = commands.add_parser("phase", help="Rotate two packets with a relative phase.")
    ph.add_argument("rotation", type=float, help="rotation in degrees")
    ph.add_argument("angle", type=float, help="relative phase in degrees")
    group = commands.add_parser("ball", help="Recover a rational ball from a finite quotient.")
    for name in ("a", "b", "fields"):
        group.add_argument(name, type=int)
    rate = commands.add_parser("sign", help="Sum the first outer spheres at three.")
    rate.add_argument("count", type=int)
    args = parser.parse_args()
    try:
        if args.action == "phase":
            p, q, score = phase(args.rotation, args.angle)
            print("Input probabilities     0.500000   0.500000")
            print(f"Output probabilities    {p:.6f}   {q:.6f}")
            print(f"Averaged concentration  {score:.9f}")
        elif args.action == "ball":
            q, m, size, index = ball(args.a, args.b, args.fields)
            print(f"Reduced scale {q}, ambient quotient (Z/{m}Z)^{args.fields}")
            print(f"Window generators       {q.numerator} e_i modulo {m}")
            print(f"Reciprocal generators   {q.denominator} e_i modulo {m}")
            print(f"Window order {size}, index {index}, Haar volume {q**(-args.fields)}")
        else:
            head, tail, gain = sign(args.count)
            print("j   Haar volume   Fourier mass   Contribution relative to 1/8")
            for j in range(1, args.count+1):
                print(j, *sphere(j), sep="   ")
            print(f"Forward ratio {head} + {tail} = {head+tail}")
            print(f"Reverse factor {gain} ({log2(float(gain)):.8f} bits per copy)")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
