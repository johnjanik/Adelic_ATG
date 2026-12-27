"""Note 50. Exact finite tables for independent records with one readable pointer."""
import argparse
from fractions import Fraction as Q
from math import fsum, log2


def rank(matrix):
    """Eliminate exactly, using the first nonzero entry of each new row."""
    pivots = {}
    for row in matrix:
        v = list(map(Q, row))
        for j in range(len(v)):
            a = v[j]
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [x / a for x in v]
                break
            v = [x - a * y for x, y in zip(v, pivots[j])]
    return len(pivots)


def gram(rows, weights):
    """The rows are real signs indexed by the pointer outcomes."""
    if not rows or not weights or min(weights) <= 0 or sum(weights) != 1:
        raise ValueError("Use rows and a strictly positive probability distribution.")
    if any(len(x) != len(weights) or set(x) - {-1, 1} for x in rows):
        raise ValueError("Every row must give one sign for each outcome.")
    return [[sum(Q(w) * a * b for w, a, b in zip(weights, x, y))
             for y in rows] for x in rows]


def device(kind="words"):
    """words and common agree on one record. twist has a zero mean."""
    if kind == "twist":
        return [[1, -1], [-1, 1]], [Q(1, 2)] * 2
    if kind == "identity":
        return [[1], [1]], [Q(1)]
    if kind not in ("words", "common"):
        raise ValueError("Choose words, common, twist or identity.")
    return [[1 - 2 * (t == (i if kind == "words" else 0))
             for t in range(8)] for i in range(8)], [Q(1, 8)] * 8


def table_stats(rows, weights):
    """Uniform data classes, arbitrary finite rational pointer distribution."""
    full = gram([[1] * len(weights)] + rows, weights)
    g = [x[1:] for x in full[1:]]
    n = len(rows)
    means = set(full[0][1:])
    # Two pointer words are indistinguishable on balanced products precisely
    # when their sign columns agree up to one overall sign.
    reduced = {tuple(a * col[0] for a in col) for col in zip(*rows)}
    return {"one-step mean": means.pop() if len(means) == 1 else "varies",
            "balanced rank": rank(g), "rank with idle": rank(full),
            "shared J": sum(map(sum, g)) / n**2,
            "variance": 1 - sum(x*x for row in g for x in row) / n**2,
            "distinct balanced pointer outcomes": len(reduced)}


def exchange(i=0, j=0, k=1, l=1, one=False):
    """Swap the first entries in pairs (i, j), (k, l) of the eight-class model."""
    if not all(0 <= a < 8 for a in (i, j, k, l)):
        raise ValueError("Class labels must lie between 0 and 7.")
    rows, _ = device()

    def product(a, b, c, d):
        return sum(Q(rows[a][t] * rows[b][t] * rows[c][u] * rows[d][u],
                     8 if one else 64)
                   for t in range(8) for u in ([t] if one else range(8)))
    before, after = product(i, j, k, l), product(k, j, i, l)
    return {"original": before, "exchanged": after,
            "absolute change under half-sum": abs(before - after) / 2}


def cost(n, labels, independent=False):
    """Independent eight-class answers at power n and b shared 3-bit words."""
    if not (1 <= n <= 512 and 0 <= labels <= 512):
        raise ValueError("Use 1 to 512 trials and 0 to 512 supplied words.")
    supply = 8**labels
    target = 8**n * (supply if independent else 1)
    copies = (target + supply - 1) // supply
    bits = copies.bit_length() - 1
    return {"input rank": supply, "target rank": target, "exact copies": copies,
            "extra bits": bits, "extra bits per trial": Q(bits, n)}


def entropy(bits=3, active=Q(1), delta=Q(1, 4)):
    """Normalized length-two chains at p=2. Use floats for entropy values."""
    active, delta = Q(active), Q(delta)
    if not 2 <= bits <= 24 or not 0 <= active <= 1 or not 0 < delta < Q(1, 2):
        raise ValueError("Require 2 <= bits <= 24, 0 <= active <= 1 and 0 < delta < 1/2.")
    n, middle = 2**bits, Q(2, 9)
    g = 1 - 4 * active / n
    diff = Q(n - 1, n)
    variance = diff * (1 - g**2)
    scale = delta**4 * middle * variance
    b = 2 * delta**2

    # Evaluate F(u) - F(v) by a positive series, also for nearly equal u,v.
    # u = delta^2 < 1/4, v = g*u. Factor out 1-g^2 before converting to float.
    u2, g2 = float(delta**4), float(g**2)
    geom, power, terms = 0., 1., []
    for j in range(1, 21):
        geom = 1 + g2 * geom
        terms.append(power * geom / (j * (2*j - 1)))
        power *= u2
    loss = float(scale) * fsum(terms)
    h = sum(float(x) * (log2(x.denominator) - log2(x.numerator)) for x in (active, 1 - active) if x)
    return {"classes": n, "one-step mean": 1 - 2 * active / n, "off diagonal": g,
            "shared J": 1 - diff * (1 - g), "variance": variance,
            "balanced rank": n if active else 1,
            "rank with idle": n + (active < 1) if active else 1,
            "unassisted bits": bits if active else 0,
            "label entropy in bits": h + bits * float(active),
            "lower bound in nats": scale / (1 + b),
            "loss in nats": loss, "upper bound in nats": scale / (1 - b)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    a = sub.add_parser("exchange", help="Compare two repetitions at prime two")
    a.add_argument("classes", type=int, nargs=4, metavar="CLASS")
    a.add_argument("--one", action="store_true", help="Reuse one pointer for all four records")
    a = sub.add_parser("cost", help="Count direct copies for n independent answers")
    a.add_argument("trials", type=int)
    a.add_argument("labels", type=int, help="Number of supplied independent common words")
    a.add_argument("--return-word", action="store_true", help="Return all labels independently")
    a = sub.add_parser("entropy", help="Dilute the sign control on length-two chains")
    a.add_argument("--bits", type=int, default=3)
    a.add_argument("--active", type=Q, default=Q(1))
    a.add_argument("--delta", type=Q, default=Q(1, 4))
    a = sub.add_parser("table", help="Compare balanced and idle tests")
    a.add_argument("kind", choices=["words", "common", "twist", "identity"])
    a.add_argument("--matrix", action="store_true")
    args = p.parse_args()
    try:
        if args.mode == "exchange":
            result = exchange(*args.classes, one=args.one)
        elif args.mode == "cost":
            result = cost(args.trials, args.labels, args.return_word)
        elif args.mode == "entropy":
            result = entropy(args.bits, args.active, args.delta)
        else:
            rows, weights = device(args.kind)
            if args.matrix:
                print("Balanced table")
                for row in gram(rows, weights):
                    print(" ".join(f"{str(x):>4}" for x in row))
            result = table_stats(rows, weights)
    except ValueError as err:
        p.error(str(err))
    for name, x in result.items():
        value = f"{x:.12g}" if isinstance(x, float) else str(x)
        print(f"{name:<38} {value}")


if __name__ == "__main__":
    main()
