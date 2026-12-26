"""Finite experiments for Adelic ATG 33. Python 3.10+, standard library."""
import argparse
from fractions import Fraction
from math import cos, isfinite, log, log1p, radians


def validate(b, k):
    if b < 3 or b % 2 == 0 or k < b:
        raise ValueError("use an odd b >= 3 and k >= b")


def packet(b, theta):
    """Inside probability and the squared averaged density at two, with s=2."""
    validate(b, b)
    if not isfinite(theta):
        raise ValueError("use a finite angle in degrees")
    t = theta % 360
    p = {0: 1.0, 90: 0.5, 180: 0.0, 270: 0.5}.get(t, (1 + cos(radians(t))) / 2)
    return p, p*p/3 + (1-p)**2 / (3 * 4**(b-1))


def signed_orbit(i, ell, k):
    """Lift a signed orbit for reflection and half-period translation."""
    period = 2**(k+ell)
    n = 4**k
    return {j: sign * parity for base, sign in [(i, 1), (-i, -1)]
            for shift, parity in [(0, 1), (period//2, -1)]
            for j in range((base+shift) % period, n, period)}


def pairs(b, k):
    """Unnormalized disjoint signed bases of Q and Q' paired by dilation."""
    validate(b, k)
    used = set()
    for i in range(2**(k-1), 4**k, 2**k):
        if i in used:
            continue
        left = signed_orbit(i, b, k)
        used.update(left)
        right = signed_orbit(i // 2**(b-1), 1, k)
        yield left, right


def matrix(b, k):
    """Return a denominator L and the sparse integer rows of L W_b."""
    validate(b, k)
    if k > 6:
        raise ValueError("explicit matrices are limited to k <= 6")
    scale = 2**(k+1)
    rows = [{i: scale} for i in range(4**k)]
    for left, right in pairs(b, k):
        # The difference of paired unit vectors multiplied by sqrt(L).
        # Its squared norm is 2L. Reflecting in its orthogonal complement
        # exchanges the pair and fixes directions orthogonal to both.
        v = {i: 2**((b-1)//2) * s for i, s in left.items()}
        v.update({i: -s for i, s in right.items()})
        for i, vi in v.items():
            rows[i] = {j: (scale if i == j else 0) - vi*vj for j, vj in v.items()}
    return scale, rows


def apply_scaled(rows, x):
    """Apply the integer numerator matrix without rounding."""
    return [sum(v*x[j] for j, v in row.items()) for row in rows]


def local_inputs(b, k, sign):
    """Position values of h + sign Rh, with no normalization factor."""
    validate(b, k)
    x = [0] * 4**k
    period = 2**(k+b)
    for j in range(2**(k-1), len(x), period):
        x[j], x[-j] = 1, sign
        x[j+period//2], x[-j-period//2] = -1, -sign
    return x


def ball_probability(k, y):
    """Exact output probability of the half-integral ball for integer y."""
    return Fraction(sum(u*u for u in y[::2**(k-1)]), sum(u*u for u in y))


def readout(b, k, bits):
    """Endpoint pairs, first exact and then rounded down to 'bits' places."""
    validate(b, k)
    if bits < 0:
        raise ValueError("use a nonnegative precision")
    exact = (Fraction(1, 2**k), Fraction(2+2**(b-1), 2**k))
    return exact, tuple(Fraction(p * 2**bits // 1, 2**bits) for p in exact)


def ranks(b, k, n):
    """Reference, independent, batch ranks and asymptotic independent cost."""
    validate(b, k)
    if n < 1:
        raise ValueError("use a positive copy count")
    N = 4**k
    m = 2*k + 1
    # For two row spaces, the intersection of their powers is the power
    # of the intersection. Extend a shared basis to a basis of their sum.
    return N**n, (N+1)**n, N**n + m**n - (m-1)**n, log1p(1/N)/log(2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    for name, help_text in [
            ("packet", "vary the relative angle between h and Rh"),
            ("grid", "build the exact dyadic operator and test the two packets"),
            ("readout", "round the extrema for the flat input"),
            ("rates", "compare measurement choices across replicas")]:
        cmd = subs.add_parser(name, help=help_text)
        cmd.add_argument("b", type=int, help="odd outer sphere index >= 3")
        if name == "packet":
            cmd.add_argument("angle", type=float, help="relative phase in degrees")
        else:
            cmd.add_argument("k", type=int, help="grid level >= b")
        if name == "readout":
            cmd.add_argument("bits", type=int, help="binary places")
        if name == "rates":
            cmd.add_argument("n", type=int, help="number of copies")
    args = parser.parse_args()
    b = args.b
    try:
        if args.mode == "packet":
            p, c = packet(b, args.angle)
            print(f"Inside {p:.12g}   Outside {1-p:.12g}")
            print(f"Squared averaged density at two (s=2) {c:.12g}")
            print(f"Log ratio for the two signs {2*(b-1)} bits")
        elif args.mode == "grid":
            k = args.k
            scale, rows = matrix(b, k)
            denom = max(Fraction(u, scale).denominator for r in rows for u in r.values())
            print(f"{len(rows)} cells   Largest denominator {denom}")
            print(f"Position entry height {denom.bit_length()-1} bits")
            for sign in (1, -1):
                y = apply_scaled(rows, local_inputs(b, k, sign))
                print(f"Sign {sign:+d}   Window probability {ball_probability(k, y)}")
        elif args.mode == "readout":
            exact, shown = readout(b, args.k, args.bits)
            print(f"Exact range {exact[0]} to {exact[1]}")
            print(f"Displayed range {shown[0]} to {shown[1]}")
            print(f"Measured rank {1 + (shown[0] != shown[1])}")
        else:
            base, independent, batch, cost = ranks(b, args.k, args.n)
            print(f"Reference rank {base}\nIndependent rank {independent}\nBatch rank {batch}")
            print(f"Asymptotic overhead in bits per copy   Independent {cost:.10g}   Batch 0")
    except (ValueError, OverflowError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
