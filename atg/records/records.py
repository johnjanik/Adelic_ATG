#!/usr/bin/env python3
"""Examples for Adelic ATG 47. All angles are in radians."""
import argparse
from fractions import Fraction as Q
from itertools import accumulate
from math import fsum, isqrt, lcm, log, pi, sin, sqrt, tan


def validate(slots, delta):
    if slots < 1 or not 0 < delta < pi:
        raise ValueError("use at least one slot and 0 < delta < pi")


def moment(order, k):
    """Fourier coefficient of the extra law in (10)."""
    a = Q(1, order)
    return a + (1-a) * max(0, 1-abs(k)*a)**2


def hidden(order, slots, delta):
    """Identity channel with the extra phase average from page 10."""
    validate(slots, delta)
    if order < 2 or order & (order-1):
        raise ValueError("the order must be a power of two, at least 2")
    if order > 2**20:
        raise ValueError("choose order <= 2^20 for the Fourier sum")
    m, n = order, slots
    a = Q(1, m)
    # Sum the autocorrelation terms with integer arithmetic.
    partial = sum((n-k)*(m-k)**2 for k in range(1, min(m, n)))
    ret = a + (1-a)*Q(n*m*m+2*partial, n*n*m*m)
    coeffs = ((1-k/m)**2 * sin(k*delta)/k for k in range(1, m))
    arc = float(1-a)*(delta+2*fsum(coeffs))/pi
    lower = float(1-a)*max(0, 1-4/(pi*m*tan(delta/4)))
    return {"return": ret, "identity": a, "arc_lower": lower,
            "arc_mass": arc, "loss": 1-a, "first_moment": moment(m, 1)}


def source_bounds(p, limit=64):
    """Enclose the trace of the source of w_p using its common tail (page 7)."""
    if not 2 <= p <= limit:
        raise ValueError("the source threshold must lie between 2 and the cutoff")
    d, total, part = 1, Q(0), Q(0)
    for j in range(1, limit+1):
        d = lcm(d, j)
        term = Q(1, j*(j+1)*d)
        total += term
        if j >= p:
            part += term
    tail = Q(1, (limit+1)*d)
    return part/total, (part+tail)/(total+tail)


def chains(prime, b, length):
    """Best central success for b delta_1 + (1-b) Haar, equations (6)–(8)."""
    if not 2 <= prime <= 61 or any(prime % k == 0 for k in range(2, isqrt(prime)+1)):
        raise ValueError("choose a prime through 61 for the 64-term table")
    if not 0 <= b <= 1 or length < 1:
        raise ValueError("use 0 <= b <= 1 and a positive length")
    b = Q(b)
    lo, hi = source_bounds(prime)

    def avg(nu):
        return 1-(1-b)*nu*nu

    # Display midpoints. The width is enclosed with rational arithmetic.
    return {"on_chain": b+(1-b)/length,
            "trace_mean": float((avg(lo)+avg(hi))/2), "identity": b,
            "source": float((lo+hi)/2), "trace_interval_width": float(avg(lo)-avg(hi))}


def pointer(slots, delta, idle=(1, 1), shift=(1, -1)):
    """Normalize real rational amplitudes on idle slots and one bilateral shift.

    shift[j] is the coefficient at e_j. A finite difference witness exists
    exactly when the moving amplitudes sum to zero. See pages 17–19.
    """
    validate(slots, delta)
    f, e = tuple(map(Q, idle)), tuple(map(Q, shift))
    fixed = sum(x*x for x in f)
    norm2 = fixed + sum(x*x for x in e)
    if not norm2:
        raise ValueError("the pointer cannot be the zero vector")
    a = Q(fixed, norm2)
    # Only finitely many positive lags have a nonzero moving overlap.
    corr = [Q(sum(x*y for x, y in zip(e, e[k:])), norm2)
            for k in range(1, len(e))]
    partial = sum(((slots-k)*r for k, r in enumerate(corr[:slots-1], 1)), Q(0))
    ret = a + (1-a)/slots + 2*partial/(slots*slots)
    # delta - sin(delta) loses precision very near zero in the example.
    if e == (1, -1) and delta < .01:
        u = delta*delta
        integral = delta*u*(1/6-u*(1/120-u*(1/5040-u/362880)))
        arc = float(1-a)*integral/pi
    else:
        terms = [float(1-a)*delta]
        terms.extend(2*float(r)*sin(k*delta)/k for k, r in enumerate(corr, 1))
        arc = max(0, fsum(terms)/pi)
    data = {"identity": a, "arc_mass": arc,
            "support_bound": sum(bool(x) for x in e)*float(1-a)*delta/pi,
            "return": ret, "first_moment": a+(corr[0] if corr else 0)}
    if not sum(e):
        y = tuple(accumulate(e))
        cost = Q(sum(x*x for x in y), norm2)
        data.update(witness_norm_squared=cost, arc_bound=4*float(cost)*sin(delta/2)**2,
                    return_excess_bound=4*cost/(slots*slots))
    return data


def confidence(trials, hits, epsilon):
    """One-sided Hoeffding bound for a preselected number of verified flag trials."""
    if trials < 1 or not 0 <= hits <= trials or not 0 < epsilon < 1:
        raise ValueError("use 0 <= hits <= trials, trials >= 1 and 0 < epsilon < 1")
    rate = Q(hits, trials)
    radius = sqrt(-log(epsilon)/(2*trials))
    return {"flag_rate": rate, "identity_lower": max(0, float(rate)-radius),
            "confidence_at_least": 1-epsilon}


def rational(text):
    try:
        return Q(text)
    except (ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError("expected a rational number") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    for fn in (hidden, chains, pointer, confidence):
        p = sub.add_parser(fn.__name__, help=fn.__doc__.splitlines()[0])
        p.set_defaults(fn=fn)
        if fn in (hidden, pointer):
            p.add_argument("--slots", type=int, default=8)
            p.add_argument("--delta", type=float, default=.1, help="angular radius in radians")
        if fn is hidden:
            p.add_argument("--order", type=int, default=1024, help="power of two through 2^20")
        elif fn is chains:
            p.add_argument("--prime", type=int, default=3)
            p.add_argument("--b", type=rational, default=Q(1, 8))
            p.add_argument("--length", type=int, default=8)
        elif fn is pointer:
            p.add_argument("--idle", type=rational, nargs="+", default=[1, 1])
            p.add_argument("--shift", type=rational, nargs="+", default=[1, -1])
        else:
            p.add_argument("--trials", required=True, type=int)
            p.add_argument("--hits", required=True, type=int)
            p.add_argument("--epsilon", type=float, default=.05)
    args = vars(parser.parse_args())
    fn = args.pop("fn")
    try:
        data = fn(**args)
    except (ValueError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    if fn is confidence:
        print("Requires a verified uniform identity branch and independent fixed-count trials.")
    if fn is pointer and "arc_bound" not in data:
        print("Moving amplitudes do not sum to zero. Only the support bound is shown.")
    for label, value in data.items():
        exact = f"  ({value})" if isinstance(value, Q) else ""
        print(f"{label.replace('_', ' '):25s} {float(value):.12g}{exact}")


if __name__ == "__main__":
    main()
