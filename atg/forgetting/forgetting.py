"""Note 51. Recovery, replica thresholds and finite precision. Python 3.10+."""
import argparse
from fractions import Fraction as Q
from math import ceil, fsum, isqrt, log1p, sin, sqrt


def probe(device="parity", delta=Q(1, 4), experiment="transported"):
    """Normalized chains of length two at 2. Return losses for one stationary tilt."""
    delta = Q(delta)
    if not 0 < delta < Q(1, 2):
        raise ValueError("Use a strength strictly between 0 and 1/2.")
    if experiment not in ("transported", "static", "proper"):
        raise ValueError("Use transported, static or proper.")
    models = {"common": (Q(1), Q(1, 2)), "eight": (Q(1, 2), Q(7, 8)),
              "parity": (Q(0), Q(1, 2))}
    if device not in models:
        raise ValueError("Use common, eight or parity.")
    g, distinct = models[device]
    # The proper stationary marginal has no moving term. Static data never
    # acquire the pointer phase. Only the transported test sees this coupling.
    if experiment != "transported":
        g = Q(1)
    u = delta**2 if experiment != "proper" else Q(0)
    nu = Q(2, 9)
    variance = distinct * (1 - g*g)
    # F(u) = sum_{j>=1} u^(2j)/(2j*(2j-1)), |u| < 1/4.
    def entropy(x):
        return fsum(float(x)**(2*j)/(2*j*(2*j - 1)) for j in range(1, 21))
    angle = log1p(float(u)) - log1p(-float(u))
    return {"middle amplitude": u, "retained amplitude across classes": u*g,
            "entropy loss in nats": float(2*nu*distinct)*(entropy(u) - entropy(u*g)),
            "modular defect": float(2*nu*variance)*sin(angle)**2,
            "input relative entropy": float(2*nu)*entropy(u),
            "variance of density": 2*nu*u*u*variance}


def lines(v):
    """Two rank-one projections with overlap v. All squares are exact."""
    v = Q(v)
    if not 0 <= v <= 1:
        raise ValueError("Overlap must be between 0 and 1.")
    return {"overlap": v, "commutator squared": v*v*(1 - v*v),
            "variance on the graph": 1 - v*v,
            "commute": v in (0, 1), "lossless": v == 1}


def threshold(a=Q(3, 5), n=4):
    """Sufficient guarantee only under exact commutation and the atom condition."""
    a = Q(a)
    if not 0 <= a <= 1 or n < 1:
        raise ValueError("Use a probability in [0,1] and at least one pair.")
    required = Q(n+2, 2*(n+1))
    beta = 2*a - 1
    result = {"identity mass": a, "tested pairs": n, "threshold": required,
              "guaranteed": a >= required,
              "first sufficient count": max(1, ceil(1/beta) - 1) if beta > 0 else "none"}
    if 0 <= beta < Q(1, n+1):
        slack = 1 - (n+1)*beta
        length = max(n+1, ceil(beta*n*(n+1)/slack))
        result.update({"ratio atom": beta, "Fejer length": length,
                       "density floor": slack - beta*n*(n+1)/length})
    return result


def witness_moment(n, beta, length, j):
    """Exact Fourier coefficient of the law (8), including its atom at 1."""
    beta, j = Q(beta), abs(j)
    if n < 1 or length <= n or beta < 0 or 1-(n+1)*beta < beta*n*(n+1)/length:
        raise ValueError("The parameters do not certify the nonnegative density (8).")
    roots = n if j % (n+1) == 0 else -1
    background = 1 - (n+1)*beta if j == 0 else 0
    correction = beta*j/length if j <= n else 0
    return beta + background + beta*roots*max(0, 1-Q(j, length)) - correction


def moment(j, length):
    """Ratio law (9) approximating the sign example by a continuous component."""
    if length <= 1:
        raise ValueError("Length must exceed one.")
    j = abs(j)
    return (Q(1) + (-1)**j * max(0, 1-Q(j, length)))/2


def finite(n=4, length=1024, a=Q(3, 5)):
    a = Q(a)
    if not (1 <= n < length and Q(1, 2) <= a <= Q(3, 4)):
        raise ValueError("Use 1 <= pairs < length and 1/2 <= mass <= 3/4.")
    # Odd overlaps increase toward 1/2. Even overlaps decrease toward 1/2.
    # The even maximum is attained closest to 1/sqrt(2).
    pivot = length - isqrt(length*length//2)
    candidates = {1, n, n-1, 2*pivot, 2*(pivot-1)}
    def square(j):
        return lines(moment(j, length))["commutator squared"]
    worst = max(square(j) for j in candidates if 1 <= j <= n)
    return {"one-step mean": Q(1, 2) + (a-Q(1, 2))/length,
            "maximum squared commutator": worst, "maximum commutator": sqrt(worst),
            "commutator bound": sqrt(Q(n, length)),
            "variance": (1-moment(1, length)**2)/2}


def uniform(a=Q(3, 5), e=Q(1, 8)):
    """Theorem 14 assumes the norm bound at every pair count."""
    a, e = Q(a), Q(e)
    if not (0 <= e < Q(1, 2) and 0 <= a <= 1):
        raise ValueError("Use 0 <= error < 1/2 and a probability in [0,1].")
    cut = (1+e+e**2)/2
    result = {"strict mass threshold": cut, "uniform norm bound": e*sqrt(1-e**2),
              "guaranteed": a > cut}
    if a > cut:
        result.update({"common phase probability at least": 1-e**2,
                       "identity flag at least": a-e**2, "variance at most": e**2})
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    m = sub.add_parser("probe", help="Two-level chain experiment")
    m.add_argument("device", choices=("parity", "common", "eight"))
    m.add_argument("--delta", type=Q, default=Q(1, 4))
    m.add_argument("--experiment", choices=("transported", "static", "proper"),
                   default="transported")
    m = sub.add_parser("lines", help="Commutation versus equality")
    m.add_argument("v", type=Q)
    for name, desc in (("threshold", "Exact commutation through n pairs"),
                       ("finite", "Approximate tests for the law (9)"),
                       ("uniform", "Uniform bound on all tests under Theorem 14")):
        m = sub.add_parser(name, help=desc)
        m.add_argument("--mass", type=Q, default=Q(3, 5), dest="a")
        if name != "uniform":
            m.add_argument("--pairs", type=int, default=4, dest="n")
        if name == "finite":
            m.add_argument("--length", type=int, default=1024)
        if name == "uniform":
            m.add_argument("--error", type=Q, default=Q(1, 8), dest="e")
    options = vars(p.parse_args())
    methods = {f.__name__: f for f in (probe, lines, threshold, finite, uniform)}
    fn = methods[options.pop("command")]
    try:
        data = fn(**options)
    except ValueError as exc:
        p.error(str(exc))
    for label, value in data.items():
        shown = f"{value:.12g}" if isinstance(value, float) else str(value)
        print(f"{label:<38} {shown}")


if __name__ == "__main__":
    main()
