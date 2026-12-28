"""BHI-07. Conditional entropies, experimental witnesses and clean controls."""
from __future__ import annotations

import argparse
import csv
import sys
from functools import lru_cache
from itertools import combinations
from math import comb, fsum, lcm, log, log1p, sqrt


def shell_sum(stop=80):
    """Return the truncated normalizer and a rigorous bound on its tail."""
    if stop < 2:
        raise ValueError("at least two depth shells")
    ell, terms = 1, []
    for j in range(1, stop + 1):
        ell = lcm(j, ell)
        terms.append(1/(j*(j+1)*ell))
    return fsum(terms), 1/((stop+1)*ell)


V0, TAIL = shell_sum()
GAMMA = 1/(24*V0**2)
LAM = GAMMA**2
ALPHA = 1 + log(2)/log(1+sqrt(2))


def sizes(n):
    if n < 4 or n % 2:
        raise ValueError("even n >= 4 required")
    return n//2, n-1


def phi(z):
    if not -1 < z < 1:
        raise ValueError("positive perturbed density required")
    return (1+z)*log1p(z)+(1-z)*log1p(-z)


def pair_loss(n, multiplier):
    m, q = sizes(n)
    if abs(multiplier) > 1:
        raise ValueError("multiplier outside [-1,1]")
    return m/(2*q)*(phi(LAM)-phi(LAM*multiplier))


@lru_cache(maxsize=256)
def incidence(n):
    """Eigenvalues of the incidence products, by degree on the survivor slice."""
    m, q = sizes(n)
    k = m-1
    return tuple((comb(q, j)-(comb(q, j-1) if j else 0),
                  tuple(comb(k-j, u-j)*comb(q-u-j, k-u)
                        for u in range(j, k+1))) for j in range(k+1))


def spectrum(n, z=LAM):
    """Normalized trace density with entry z**(Hamming distance/2)."""
    m, _ = sizes(n)
    if not 0 <= z <= 1:
        raise ValueError("use 0 <= z <= 1")
    weights = [z**(m-1-u)*(1-z)**u for u in range(m)]
    return [(mult, fsum(a*b for a, b in zip(col, weights[j:])))
            for j, (mult, col) in enumerate(incidence(n))]


def information(n, z=LAM):
    m, q = sizes(n)
    return fsum((mult/comb(q, m))*t*log(t) for mult, t in spectrum(n, z) if t > 0)


def replicated(n, g=.5):
    """Loss against conditioned trace for independent site amplitude g."""
    m, q = sizes(n)
    if not 0 <= g <= 1:
        raise ValueError("use g in [0,1]")
    c = g*g
    return dict(delta=1-c, corrected=1-c*c, pair=pair_loss(n, c),
                total=information(n)-information(n, LAM*c),
                floor=(m-1)*m/(2*q)*LAM**2*(1-c))


def reversal(n, p=None):
    m, q = sizes(n)
    if p is None:
        p = 1/m
    if not 0 <= p <= 1:
        raise ValueError("use p in [0,1]")
    x, y = 1-p/m, 1-(2-1/m)*p
    real, imag = pair_loss(n, x), pair_loss(n, y)
    return dict(x=x, y=y, delta_x=1-x*x, delta_xy=1-(x*x+y*y)/2,
                loss_x=real, loss_xy=(real+imag)/2)


def equatorial(n, eta):
    m, q = sizes(n)
    if not 0 <= eta <= .5:
        raise ValueError("use eta in [0,1/2]")
    # Retain the exact finite P_1 in the proof on p. 15.
    return (min(.5, eta/(1-m/q)+2*eta**2),
            min(.5, 3*eta+2*eta**2), min(.5, (1+2*n)*eta+2*eta**2))


@lru_cache(None)
def tree(h):
    if h < 0:
        raise ValueError("negative level")
    if h < 2:
        return 1, 1
    a, b = tree(h-2)
    c, d = tree(h-1)
    return a+2*c, 4*b+4*d


def level(d):
    if d < 1:
        raise ValueError("use at least one predicate")
    h = 0
    while tree(h)[0] < d:
        h += 1
    return h


def trees(d):
    """Calls for a padded three-child tree and a padded binary commutator."""
    h = level(d)
    slots, calls = tree(h)
    return h, slots, calls, 4**((d-1).bit_length())


def cycle(i, j, k):
    out = list(range(7))
    out[i], out[j], out[k] = j, k, i
    return tuple(out)


ID = tuple(range(7))
A, B, C = cycle(2, 3, 6), cycle(0, 1, 2), cycle(3, 4, 5)


def inverse(a):
    return tuple(a.index(i) for i in ID)


def compose(*perms):
    out = ID
    for p in perms:
        out = tuple(out[i] for i in p)
    return out


def gate(a, b, c):
    d = compose(a, b, inverse(a))
    return compose(d, c, inverse(d), inverse(c))


def conjunction(bits, goal=A):
    """Compile on every starting neutral state. Count padded leaf calls."""
    def recurse(arr, h, tgt):
        if h < 2:
            return (tgt if arr[0] else ID), 1
        u, v = tree(h-2)[0], tree(h-1)[0]
        a, la = recurse(arr[:u], h-2, A)
        b, lb = recurse(arr[u:u+v], h-1, B)
        c, lc = recurse(arr[u+v:], h-1, C)
        p = gate(a, b, c)
        # The relabeling is compiled independently of the truth values.
        def ordering(t):
            start = next(i for i in ID if t[i] != i)
            return [start, t[start], t[t[start]]] + [i for i in ID if t[i] == i]
        names = dict(zip(ordering(gate(A, B, C)), ordering(tgt)))
        relabel = tuple(names[i] for i in ID)
        return compose(relabel, p, inverse(relabel)), 4*la+2*lb+2*lc

    h = level(len(bits))
    return recurse(tuple(bits)+(True,)*(tree(h)[0]-len(bits)), h, goal)


def four(word, minimal=False):
    """Return data, charged and neutral registers, sign, fixed list and currents.

    The chosen crossing sign on balance is -1. Persist the charge on each
    carrier wire and each bit wire between successive visits to that bit.
    """
    if len(word) != 4 or any(b not in (0, 1) for b in word):
        raise ValueError("four bits required")
    x, charge, flag, test = list(word), 0, 0, 0
    schedule, currents, last = [], {}, {}

    def visit(i, swap=False):
        nonlocal charge
        t = len(schedule)
        if i in last:
            currents[("site", last[i], t)] = x[i]
        if t:
            currents[("mobile", t-1, t)] = charge
        schedule.append(i)
        last[i] = t
        if swap:
            charge, x[i] = x[i], charge
        return x[i]

    def parity():
        z = 1
        for i in range(4):
            z ^= visit(i)
        return z

    def exchange(i, j, enable):
        for k in (i, j, i):
            visit(k, enable)

    flag ^= parity()
    sign = 1-2*flag
    if minimal:
        flag ^= parity()
        # Move along a path in the Johnson graph, then reverse its first edge.
        for j in (1, 2, 3):
            src = {0, j}
            dst = set(range(4))-src
            mid = {0, min(dst)}
            for a, b in ((src, mid), (mid, dst), (src, mid)):
                i0, i1 = sorted(a ^ b)
                one, zero = min(a & b), min(set(range(4))-(a | b))
                for stage in range(2):
                    visit(one, True)
                    flag ^= charge & (1-visit(zero))
                    visit(one, True)
                    if stage == 0:
                        exchange(i0, i1, flag)
    else:
        exchange(0, 1, flag)
        exchange(2, 3, flag)
        test ^= 1 ^ visit(0) ^ visit(1)
        exchange(0, 2, flag & test)
        exchange(1, 3, flag & test)
        test ^= 1 ^ visit(0) ^ visit(1)
        flag ^= parity()
    return tuple(x), charge, flag, test, sign, tuple(schedule), currents


def wire_supports(minimal=False):
    """Enumerate minimum supports on the six balanced inputs."""
    data = {tuple(int(j in src) for j in range(4)): None
            for src in combinations(range(4), 2)}
    for word in data:
        data[word] = four(word, minimal)[-1]

    def determines(e, coords):
        by_key = {}
        for word, values in data.items():
            key = tuple(word[j] for j in coords)
            if by_key.setdefault(key, values[e]) != values[e]:
                return False
        return True

    return {e: next(s for s in range(5)
                    if any(determines(e, idx) for idx in combinations(range(4), s)))
            for e in next(iter(data.values()))}


def table():
    yield ["n", "pointer_raw_delta", "pointer_corrected_delta", "pair_nats",
           "product_nats", "product_floor_nats", "reversal_p", "real_delta",
           "both_delta", "real_nats", "both_nats"]
    for n in range(4, 257, 2):
        a, b = replicated(n), reversal(n)
        yield [n, *(format(v, ".12g") for v in
                   (a["delta"], a["corrected"], a["pair"], a["total"], a["floor"],
                    2/n, b["delta_x"], b["delta_xy"], b["loss_x"], b["loss_xy"]))]


def controls():
    yield ["predicates", "level", "slots", "three_child_calls", "binary_calls"]
    for d in range(1, 257):
        yield [d, *trees(d)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=32)
    parser.add_argument("--g", type=float, default=.5)
    parser.add_argument("--p", type=float)
    parser.add_argument("--eta", type=float, default=.01)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--table", action="store_true")
    group.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    if args.table or args.controls:
        csv.writer(sys.stdout, lineterminator="\n").writerows(
            table() if args.table else controls())
        return
    if not 4 <= args.n <= 512 or args.n % 2:
        parser.error("choose an even record count from 4 through 512")
    n = args.n
    print(f"Computation. n = {n}. Arithmetic gamma {GAMMA:.10f}, lambda {LAM:.10f}")
    print("Computation. Independent attenuation", replicated(n, args.g))
    print("Computation. Partial flips", reversal(n, args.p))
    print("Computation. Parity error bounds at finite size, uniform and separable",
          equatorial(n, args.eta))
    print("Computation. Height, slots and calls for three-child and binary trees",
          trees(n))
    for minimal in [False, True]:
        wires = wire_supports(minimal)
        print("Computation. Neutral bits, visits, internal wires and support sum",
              1 if minimal else 2, len(four((0, 1, 0, 1), minimal)[5]),
              len(wires), sum(wires.values()))


if __name__ == "__main__":
    main()
