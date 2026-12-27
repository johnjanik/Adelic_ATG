#!/usr/bin/env python3
"""Exact examples for Adelic ATG 48. A binary word is in reading order."""
import argparse
from fractions import Fraction as Q


def chain(h, n):
    """Equal-sign events for n consecutive active valuations, equations (11)-(12)."""
    if not 2 <= h <= 32 or not 1 <= n <= 128:
        raise ValueError("use 2 <= h <= 32 and 1 <= length <= 128")
    r = 1-Q(1, 2**h)
    a = (2*r-1)**2
    both = r*r+(1-r)**2
    return {"visible chain": a+(1-a)*Q(1, 2**(n-1)),
            "hidden chain": r**n+(1-r)**n, "channel identity": a,
            "visible uniform": a, "hidden uniform": Q(0),
            "replicated identity": a*a, "replicated hidden chain": both**n+(1-both)**n,
            "return": a+(1-a)/n}


def steps(h, gap):
    """Correlation of two prime edges with start valuations gap apart."""
    if gap < 0:
        raise ValueError("the separation cannot be negative")
    a = chain(h, 1)["channel identity"]
    return {"shared visible": Q(1) if not gap else a,
            "shared hidden": Q(1) if not gap else (a if gap == 1 else a*a),
            "fresh pointers": a*a}


def removals(n):
    """Words for the first negative sign. Low 2-adic digits are printed first."""
    if not 1 <= n <= 16:
        raise ValueError("choose 1 to 16 signs for the explicit word grid")
    remaining = list(range(4))
    out = {}
    for j in range(1, n+1):
        live = [2*i+d for i in remaining for d in (0, 1)]
        # Stage j addresses the j-th word of the breadth-first list.
        word = format(j, "b")[1:]
        target = int("0"+word, 2)
        size = 1 << (j+2-len(word))
        first = target*size
        chosen = set()
        if sum(first <= i < first+size for i in live) == size:
            chosen.add(first)
        # Fill in at the 1/6, 3/6 and 5/6 ranks of the original sorted live list.
        for k in (1, 3, 5):
            if len(chosen) < 3:
                chosen.add(live[k*len(live)//6])
        out[j] = frozenset(chosen)
        remaining = [i for i in live if i not in chosen]
    return out


def signs(word, removed=None):
    """Return s_1,...,s_n. With no removal schedule, use the visible rule."""
    if len(word) < 3 or set(word)-{"0", "1"}:
        raise ValueError("supply at least three binary digits in reading order")
    n = len(word)-2
    tail = tuple(1-2*int(b) for b in word[2:])
    if removed is None:
        return (1,)*n if word[:2] == "00" else tail
    for k in range(1, n+1):
        if int(word[:k+2], 2) in removed[k]:
            return (1,)*(k-1)+(-1,)+tail[k:]
    return (1,)*n


def grid(n):
    """0 = a negative sign seen, 1 = unresolved, 2 = certified."""
    holes = removals(n)
    rows = [[], []]
    for i in range(2**(n+2)):
        w = format(i, f"0{n+2}b")
        rows[0].append(2 if w.startswith("00") else int(-1 not in signs(w)))
        rows[1].append(int(-1 not in signs(w, holes)))
    return rows


def digits(n):
    if not 1 <= n <= 2048:
        raise ValueError("choose 1 to 2048 signs")
    total = 2**(n+2)
    return {"words": total, "candidates": 2**n+3,
            "visible certified": 2**n, "progressive certified": 0,
            "candidate mass": Q(2**n+3, total), "full pointer": Q(1, 4),
            "conditional error": Q(3, 2**n+3)}


def delay(n):
    """Conditional tail means in the dyadic construction on page 16."""
    if not 2 <= n <= 256:
        raise ValueError("choose a cutoff between 2 and 256")
    q = Q(1, 2**n)
    return {"skip mean": 1-q/2, "exception mass": q/4,
            "balanced coin rate": 3*q-q*q, "channel identity": Q(1, 4),
            "pointer identity": Q(0), "error on first tail sign given skip": q/4}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(required=True)
    c = sub.add_parser("chain", help="compare visible and hidden records")
    c.add_argument("--bits", type=int, default=2)
    c.add_argument("--length", type=int, default=8)
    c.set_defaults(fn=lambda a: chain(a.bits, a.length))
    s = sub.add_parser("steps", help="reuse the pointer across two marked edges")
    s.add_argument("--bits", type=int, default=2)
    s.add_argument("--gap", type=int, default=2)
    s.set_defaults(fn=lambda a: steps(a.bits, a.gap))
    d = sub.add_parser("digits", help="count finite certificates")
    d.add_argument("--signs", type=int, default=4)
    d.add_argument("--grid", action="store_true", help="print all words in two grids, at most 8 signs")
    d.set_defaults(fn=lambda a: digits(a.signs))
    u = sub.add_parser("delay", help="match a given initial segment")
    u.add_argument("--cutoff", type=int, default=6)
    u.set_defaults(fn=lambda a: delay(a.cutoff))
    args = p.parse_args()
    try:
        if getattr(args, "grid", False):
            if args.signs > 8:
                raise ValueError("use at most 8 signs to print the grid")
            print("Each row starts with its two printed digits.  + exact   ? candidate   . rejected")
            for label, row in zip(("Visible", "Progressive"), grid(args.signs)):
                print(label)
                width = len(row)//4
                for j in range(4):
                    print(f"{j:02b}  "+''.join(".?+"[i] for i in row[j*width:(j+1)*width]))
        for name, value in args.fn(args).items():
            approximate = f"  ({float(value):.10g})" if isinstance(value, Q) and value.denominator > 1 else ""
            print(f"{name:40s} {value}{approximate}")
    except ValueError as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
