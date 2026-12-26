"""Interactive arithmetic in Adelic ATG 30. Only the standard library is needed."""
import argparse
from fractions import Fraction as Q
from math import exp, expm1, log, log1p


def source(m, b, h):
    """Finer translates in one coordinate, and the source depth threshold."""
    if m < 2 or b < 2 or b % m:
        raise ValueError("b must be a positive multiple of m >= 2.")
    return range(h % m, b, m), log1p(1 / b)


def leading(x):
    """First nonzero ternary digit as a sign, for nonzero integer x."""
    if x == 0:
        raise ValueError("Zero has no leading unit digit.")
    while x % 3 == 0:
        x //= 3
    return 1 if x % 3 == 1 else -1


def sign(y, z):
    """Two output residues of the simultaneous sign involution of page 12."""
    f = leading(y)*leading(z) if y and z else 1
    return (f*y % 3, f*z % 3)


def compare(y, z, u, v, h, k):
    """Output residues of two records before and after a common translation."""
    return ((sign(y, z), sign(u, v)), (sign(y+h, z+k), sign(u+h, v+k)))


def agree(i, j):
    """Conditional probability given ternary valuations of the differences."""
    if i < 0 or j < 0:
        raise ValueError("Use nonnegative valuations.")
    if i == j == 0:
        return Q(0)
    if min(i, j) == 0:
        return (1 - Q(2, 3**max(i, j)))/9
    return 1 - Q(4, 9)*(Q(1, 3**i) + Q(1, 3**j))


def moments():
    """First two exact moments of conditional agreement, including all digits."""
    # Conditional on i >= 1, P(i=r) = 2/3**r, r >= 1.
    a, b = (Q(2, 3**(k+1)-1) for k in (1, 2))
    both_mean = 1 - Q(8, 9)*a
    both_square = 1 - Q(16, 9)*a + Q(16, 81)*(2*b + 2*a*a)
    one_mean = (1 - 2*a)/9
    one_square = (1 - 4*a + 4*b)/81
    return ((both_mean + 4*one_mean)/9, (both_square + 4*one_square)/9)


def bound(m, s, delta, steps=500):
    """Minimum of the bounds (10) for b = m, 2m, ..., steps*m, capped at 1."""
    if m < 2 or s < 1 or steps < 1 or not 0 <= delta <= 0.25:
        raise ValueError("Use m >= 2, positive s and steps, and 0 <= delta <= 1/4.")
    def log_beta(t):
        return s * log1p(-log1p(1/t)/log(2))
    if not delta:
        return 0.0, None
    def estimate(b):
        log_term = log(2*delta) + s*(log(m)+log(b)) - log_beta(m)
        if log_term >= 0:
            return 1.0
        return min(1.0, -expm1(2*log_beta(b)) + exp(log_term))
    return min((estimate(m*j), m*j) for j in range(1, steps+1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    commands = {}
    for name, args in (("source", "m b h"), ("sign", "y z u v h k"),
                       ("defect", ""), ("bound", "m s")):
        commands[name] = subs.add_parser(name)
        for arg in args.split():
            commands[name].add_argument(arg, type=int)
    commands["bound"].add_argument("delta", type=float)
    commands["bound"].add_argument("--steps", type=int, default=500)
    args = parser.parse_args()
    try:
        if args.action == "source":
            residues, cut = source(args.m, args.b, args.h)
            print(f"Modular shift {(args.b+1)}/{args.b}    depth > {cut:.9f}")
            print("Translated classes modulo", args.b, list(residues[:40]),
                  "…" if args.b//args.m > 40 else "")
        elif args.action == "sign":
            rows = compare(args.y, args.z, args.u, args.v, args.h, args.k)
            for name, (x, y) in zip(("Before", "After"), rows):
                print(name, x, y, "agree" if x == y else "disagree")
        elif args.action == "defect":
            a, b = moments()
            print(f"Mean agreement {a}    second moment {b}")
            print(f"Squared L2 loss {a-b}    change probability {2*(a-b)} ({float(2*(a-b)):.5%})")
        else:
            val, b = bound(args.m, args.s, args.delta, args.steps)
            print(f"Error <= {val:.9g}", f"at b = {b}" if b else "by exact recovery")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
