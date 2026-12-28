#!/usr/bin/env python3
"""Position phase cost, arithmetic shell weights and repeated reference trials."""
from fractions import Fraction
from decimal import Decimal, localcontext
import argparse
import math
from functools import lru_cache


def normalize(n=240):
    """Return partial window integrals V and Z. See Notes 19 and 53 for tails."""
    multiple = 1
    v, z = [], []
    for j in range(1, n+1):
        multiple = math.lcm(multiple, j)
        v.append(1/(j*(j+1)*multiple))
        z.append(math.log1p(1/j)/multiple)
    return math.fsum(v), math.fsum(z)


V, Z = normalize()
THETA = V*V*math.log(2)


def source(q, theta=1.):
    """Moving amplitude of the four identical sources after restriction."""
    a, b = q.numerator, q.denominator
    if not 1 < q or a > 128 or not 0 <= theta <= 1:
        raise ValueError("Use q > 1 with numerator <= 128 and theta in [0,1].")

    def den(n):
        return n*(n+1)*math.lcm(*range(1, n+1))

    with localcontext() as ctx:
        ctx.prec = 42
        scale = Decimal(str(float(theta)))/Decimal(str(V))**2
        return (scale/(den(a)*den(b)))**4


@lru_cache(maxsize=256)
def shell(q=Fraction(2), n=320, midpoint=False):
    """Integrate the two lower-depth sections. n is the higher shell cutoff."""
    a, b = q.numerator, q.denominator
    if not 1 < q or a > 128 or not 2*q <= n <= 768:
        raise ValueError("Use 1 < A/B, A <= 128 and 2q <= n <= 768.")
    lcm = [1]
    for i in range(1, n+1):
        lcm.append(math.lcm(i, lcm[-1]))
    # x = exp(lower depth). Both floor functions are constant on each piece.
    cuts = {Fraction(i, 1) for i in range(1, math.ceil(n/q)+1) if i <= n/q}
    cuts.update(Fraction(i, 1)/q for i in range(math.ceil(q), n+1))
    cuts = sorted(cuts)
    crossing, rest = [], []
    for x, y in zip(cuts, cuts[1:]):
        high, low = lcm[math.floor(x*q)], lcm[math.floor(x)]
        den = math.lcm(high//math.gcd(high, b), low//math.gcd(low, a))
        width = math.log1p(float((y-x)/x))
        if midpoint:
            # Intersect the depth interval with [log(sqrt(2)/q), log(sqrt(2))).
            upper = .5*math.log(2)
            left, right = math.log(x), math.log(y)
            covered = max(0., min(right, upper)-max(left, upper-math.log(q)))
            covered = min(covered, width)
        else:
            covered = width if x < 2 <= x*q else 0.
        crossing.append(covered/den)
        rest.append((width-covered)/den)
    inside = math.fsum(crossing)
    total = inside + math.fsum(rest)
    w = inside/total
    p = 2*w*(1-w)
    nu = (total*total/(a*b*Z**2))**2
    tail = 2*b*(1+1/n)*2.**(-n)
    return {"one-arm crossing": w, "record sign change": p,
            "pair mismatch": 2*p*(1-p), "graph weight": nu,
            "section integral": total, "omitted integral upper bound": tail}


def phase_cost(u):
    return 2*u*math.atanh(u)


def entropy(u):
    return u*math.atanh(u)+.5*math.log1p(-u*u)


def edge(u=1/16, g=0.):
    """Two normalized levels. g is the modulus of the averaged phase."""
    if not 0 <= u <= .5 or not 0 <= g <= 1:
        raise ValueError("Use amplitude in [0,1/2] and mean in [0,1].")
    j, r = phase_cost(u), phase_cost(g*u)
    return {"joint cost": j, "reduced cost": r, "lost cost": j-r,
            "mutual information": entropy(u)-entropy(g*u),
            "variance": u*u*(1-g*g)}


def sector(theta=1.):
    """Contribution of the particular pair of vertices on page 6, in nats."""
    u = float(source(Fraction(2), theta))
    mass = (.5*math.log(2))**3*math.log(5/4)/(128*math.pi**4*Z**4)
    return {"arithmetic amplitude": u, "sector weight": mass,
            "conditional joint cost": phase_cost(u), "conditional reduced cost": 0.,
            "sector contribution to global gap": mass*phase_cost(u)}


def weak(theta=1., g=0.):
    if not (theta == 0 or 1.e-30 <= theta <= 1):
        raise ValueError("Use zero or 1e-30 <= theta <= 1.")
    u = theta**4/16
    data = edge(u, g)
    kappa = (1-g*g)/256
    return {"effective amplitude": u, "lost cost": data["lost cost"],
            "normalized gap": data["lost cost"]/(2*theta**8) if theta**8 else kappa,
            "limiting coefficient": kappa}


def residue_bound(n=12, count=48):
    """Uniform bound on the remaining mutual information for Note 50."""
    if not 0 <= n <= 1024 or not 2 <= count <= 4096:
        raise ValueError("Use 0 <= n <= 1024, 2 <= count <= 4096.")
    # C2 < 5/2 and 1/(1-b) <= 8/7.
    scale = 2.**(-n)*2.5
    head = math.fsum((a-1)*min(1., scale*(a+5))/(256*a**12)
                     for a in range(2, count+1))
    tail = min(1/(2560*count**10), 3.5*scale/(2304*count**9))
    return {"initial segment bound": head*8/7, "tail bound": tail*8/7,
            "residual bound in nats": (head+tail)*8/7,
            "sign table bits": sum(math.comb(n, k) for k in range(4))}


def binomial(n, p):
    """Distribution of n independent signs with plus probability p."""
    if n == 0:
        return [1.]
    mode = math.floor((n+1)*p)
    w = [0.]*(n+1)
    w[mode] = 1.
    for j in range(mode, 0, -1):
        w[j-1] = w[j]*j*(1-p)/((n-j+1)*p)
    for j in range(mode, n):
        w[j+1] = w[j]*(n-j)*p/((j+1)*(1-p))
    total = math.fsum(w)
    return [v/total for v in w]


def logcosh(x):
    if abs(x) < .5:
        return math.log1p(2*math.sinh(x/2)**2)
    return abs(x) + math.log1p(math.exp(-2*abs(x))) - math.log(2)


def trials(n=64, m=32, u=1/4):
    """One fair sign is shared across all trials in the conditioned block."""
    if not 1 <= n <= 2048 or not 0 <= m <= n or not 0 <= u <= .5:
        raise ValueError("Use 1 <= n <= 2048, 0 <= m <= n and u in [0,1/2].")
    a, p = math.atanh(u), (1+u)/2
    full = math.fsum(w*logcosh(a*(2*j-n)) for j, w in enumerate(binomial(n, p)))
    left, right = binomial(n-m, p), binomial(m, p)
    tab = [logcosh(a*(2*j-n)) for j in range(n+1)]
    mixed = math.fsum(w*v*tab[i+m-j] for i, w in enumerate(left)
                      for j, v in enumerate(right))
    cost = phase_cost(u)
    reduced = 0. if m in (0, n) else max(0., full-mixed)
    return {"joint per trial": cost*m/n, "reduced per trial": reduced/n,
            "limiting rate at this fraction": cost*min(m, n-m)/n,
            "lost per trial": cost*m/n-reduced/n,
            "information in one common sign": a*n*u-full,
            "fresh signs reduced rate": 0.}


def number(text):
    try:
        return float(Fraction(text))
    except (ValueError, ZeroDivisionError, OverflowError) as err:
        raise argparse.ArgumentTypeError("Use a decimal or a fraction.") from err


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    shell_p = sub.add_parser("shell", help="Four arithmetic arms")
    shell_p.add_argument("--mark", type=Fraction, default=Fraction(2))
    shell_p.add_argument("--cutoff", type=int, default=320)
    shell_p.add_argument("--midpoint", action="store_true",
                         help="Cut at half of the first shell in depth")
    edge_p = sub.add_parser("edge", help="A normalized block with opposite shell signs")
    weak_p = sub.add_parser("weak", help="Four-arm scaling, starting at strength 1/16")
    trials_p = sub.add_parser("trials", help="One fair sign across n trials")
    for p in (edge_p, weak_p):
        p.add_argument("--mean", type=number, default=0.)
    edge_p.add_argument("--amplitude", type=number, default=1/16)
    weak_p.add_argument("--theta", type=number, default=.5)
    trials_p.add_argument("--amplitude", type=number, default=.25)
    trials_p.add_argument("--count", type=int, default=64)
    trials_p.add_argument("--changed", type=int, default=32)
    actual = sub.add_parser("sector", help="Positive sector at two for the original four arms")
    actual.add_argument("--theta", type=number, default=1.)
    res_p = sub.add_parser("residues", help="Unresolved entropy bound for the Note 50 probe")
    res_p.add_argument("--bits", type=int, default=12)
    args = parser.parse_args()
    try:
        if args.command == "shell":
            data = shell(args.mark, args.cutoff, args.midpoint).copy()
            data.update({"ordinary amplitude": source(args.mark), "test theta": THETA,
                         "calibrated test amplitude": source(args.mark, THETA)})
        elif args.command == "sector":
            data = sector(args.theta)
        elif args.command == "edge":
            data = edge(args.amplitude, args.mean)
        elif args.command == "weak":
            data = weak(args.theta, args.mean)
        elif args.command == "trials":
            data = trials(args.count, args.changed, args.amplitude)
        else:
            data = residue_bound(args.bits)
    except (ValueError, OverflowError, ZeroDivisionError) as err:
        parser.error(str(err))
    for label, x in data.items():
        print(f"{label:<37} {x:.12g}")


if __name__ == "__main__":
    main()
