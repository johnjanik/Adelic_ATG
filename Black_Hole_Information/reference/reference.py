"""BHI-06. Python 3.10+ calculator. Analytic bounds and small routing witnesses."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import comb, log2
import sys


def fidelity(n: int, g=Q(1, 2)):
    """Optimal overlap after loss and independent dephasing on every survivor."""
    if n < 4 or n % 2 or not 0 <= g <= 1:
        raise ValueError("use even n >= 4 and a contrast between zero and one")
    m = n // 2
    return sum(comb(m, j)*comb(m-1, j)*g**(2*j) for j in range(m)) / comb(n-1, m)


def arrow_bounds(n: int, delta):
    """Bounds on entanglement fidelity from the normalized arrow deficit."""
    if n < 4 or n % 2 or not 0 <= delta <= 2:
        raise ValueError("even n >= 4 and deficit between zero and two required")
    return max(0, 1-(n//2)*delta/2), 1-delta/2


def half_size(n):
    return comb(n-1, n//2)


def cylinders(t):
    """Parameters for pp. 11-12. Bound the maximum atom by 2^(-2^t)."""
    if not 4 <= t <= 120:
        raise ValueError("use depth 4 through 120")
    prob = Q(3, 4)**t
    bins = (4**t+3**t-1)//3**t
    n = 3**t + bins*4**t + 1
    # Rounding 2^(-2^t) all the way up to 2^(-128) suffices at large t.
    atom = Q(1, 2**min(128, 2**t))
    exposure = min(1, 2*(prob+atom))
    failure = min(1, 4*prob)
    bad = min(1, failure+exposure)
    return dict(n=n, blocks=bins, exposure=exposure, failure=failure,
                lower=(1-float(bad)*(1-2**(-.5)))**2)


PATTERNS = (('00*', '0'), ('1*0', '0'), ('*11', '1'), ('010', '1'), ('101', '1'))


def assigned(word):
    """Return the induced top label and cylinder for a 3^t-bit string."""
    if len(word) == 1:
        return word, word
    if not word or len(word) % 3:
        raise ValueError("word length must be a power of three")
    k = len(word)//3
    children = [assigned(word[j:j+k]) for j in range(0, len(word), k)]
    for pat, label in PATTERNS:
        if all(c == '*' or c == row[0] for c, row in zip(pat, children)):
            return label, ''.join('*'*k if c == '*' else row[1]
                                  for c, row in zip(pat, children))
    raise ValueError("use binary words")


def vote(b: int):
    """E|sum of b independent fair signs| by binomial telescoping."""
    if b < 1:
        raise ValueError("positive block required")
    return Q(b*comb(b-1, (b-1)//2), 2**(b-1))


def visits(c: int, b: int):
    if c < 1:
        raise ValueError("positive carrier range required")
    alpha = max(0, (vote(b)-Q(c, 2))/b)
    return 2 + Q(2*alpha, 1+2*alpha)


def route_graph(w: int):
    """Small demonstration of the recursive wiring on p. 16.

    Direct edges pair equal indices. Complete connections to the inner layers
    handle the at most w/2 remaining requests. These dense test graphs are
    only used at small widths. The manuscript proves the sparse version.
    """
    if w < 1 or w & (w-1):
        raise ValueError("width must be a positive power of two")
    edges = [(i, w+i) for i in range(w)]
    if w == 1:
        return edges
    f = [(i, 2*w+j) for i in range(w) for j in range(w//2)]
    mid = [(a+2*w, b+2*w) for a, b in route_graph(w//2)]
    g = [(2*w+w//2+j, w+i) for i in range(w) for j in range(w//2)]
    return edges+f+mid+g


def switch_paths(w, inputs, outputs):
    """Compute EXTERNAL settings. Input and output indices run from 0 to w-1."""
    a, b = set(inputs), set(outputs)
    if len(a) != len(b) or not (a | b) <= set(range(w)):
        raise ValueError("incompatible endpoints")
    paths = [(i, w+i) for i in sorted(a & b)]
    source, target = sorted(a-b), sorted(b-a)
    k = len(source)
    if k:
        assert k <= w//2
        # Distinct requested ports may require further recursion.
        inner = switch_paths(w//2, range(k), range(w//2-k, w//2))
        for p in inner:
            paths.append((source[p[0]], *(2*w+x for x in p), w+target[p[-1]-w+k]))
    return paths


def run_switches(w, values, paths):
    """Fixed visits, externally supplied bits, empty carrier at all slot ends."""
    y = list(values)
    if len(y) != 4*w-2:
        raise ValueError("wrong number of graph vertices")
    graph = route_graph(w)
    forward = {e for p in paths for e in zip(p, p[1:])}
    backward = forward - {(p[-2], p[-1]) for p in paths}
    assert forward <= set(graph)
    carrier = 0
    count = 0
    for edges, active in [(graph, forward), (reversed(graph), backward)]:
        for a, b in edges:
            for i in (a, b, a):
                charge = carrier + y[i]
                if (a, b) in active:
                    y[i], carrier = carrier, y[i]
                assert carrier+y[i] == charge
                count += 1
            assert carrier == 0
    return y, count


def pair_rank(n):
    if n < 6 or n % 2:
        raise ValueError("even n >= 6 required")
    return 7*(n//2+1)+1


def transfers(m, r):
    """Lower counts from a balanced transition and from an overlap respectively."""
    if not 1 <= r <= m//2:
        raise ValueError("r out of range")
    J = range(-m, m+1, 2)
    mix = set()
    for h, k in product(range(-r, r+1), range(r-m, m-r+1)):
        if (h+k-m) % 2 == 0:
            mix.update([(h, k), (k, h), (h, h), (k, k), (h, -h), (k, -k)])
    coherence = {(0, 0)}
    for h in J:
        coherence.update([(h, h), (h, -h), (0, h), (h, 0)])
    for h, k in product(J, repeat=2):
        if abs(h-k) <= 2*r and abs(h+k) <= 2*(m-r):
            coherence.update([(h, k), (h, -k)])
    return mix, coherence


def table():
    yield ['n', 'sign_dimension', 'half_noise_fidelity', 'universal_lower_rank',
           'pair_channel_rank', 'rank_lower_intact_input', 'pair_input_fidelity']
    for n in range(6, 258, 2):
        m, d = n//2, half_size(n)
        yield [n, d, f"{float(fidelity(n)):.12g}", n+(1 if m%2 == 0 else 5),
               pair_rank(n), (m+1)**2, f"{1/d:.12g}"]


def blocks():
    yield ['r', 'mixing_blocks', 'coherence_blocks']
    for r in range(1, 9):
        yield [r, *map(len, transfers(16, r))]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--table', action='store_true')
    ap.add_argument('--blocks', action='store_true')
    ap.add_argument('--n', type=int, default=32)
    ap.add_argument('--g', type=Q, default=Q(1, 2))
    ap.add_argument('--depth', type=int, default=16)
    ap.add_argument('--charge', type=int, default=1)
    ap.add_argument('--votes', type=int, default=1)
    a = ap.parse_args()
    if a.table or a.blocks:
        csv.writer(sys.stdout, lineterminator='\n').writerows(table() if a.table else blocks())
        return
    if not 6 <= a.n <= 2048 or a.n % 2 or not 0 <= a.g <= 1:
        ap.error("choose even n from 6 through 2048 and g between zero and one")
    if not 4 <= a.depth <= 120 or a.charge < 1 or not 1 <= a.votes <= 10000:
        ap.error("use depth 4 to 120, positive charge and 1 to 10000 votes")
    n = a.n
    d = cylinders(a.depth)
    rank = pair_rank(n)
    print(f"Computation. Optimal noisy fidelity at n={n}, g={a.g} is {float(fidelity(n,a.g)):.12g}.")
    lo, hi = arrow_bounds(n, 1-a.g**2)
    print(f"Computation. Opposite-arrow gap {Q(4,n)}. With the weight decoder, "
          f"arrow bounds on fidelity [{float(lo):.6g}, {float(hi):.6g}].")
    print(f"Computation. Depth {a.depth}, n={d['n']}. Maximum relative marginal defect "
          f"at most {float(d['exposure']):.8g}. Minimum fidelity at least {d['lower']:.8g} (rounded).")
    print(f"Computation. Visit ratio lower bound {visits(a.charge,a.votes)} on the specified swap.")
    print(f"Computation. Pair update rank {rank}, cost {log2(rank):.6f} bits. "
          f"Perfect input transmission requires at least rank {(n//2+1)**2}.")
    print(f"Computation. Transfer counts at n=32 {list(blocks())[1:]}")


if __name__ == '__main__':
    main()
