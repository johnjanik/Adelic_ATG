"""BHI-12. Reversible balancing of columns.

The simulator computes controls offline and audits a fixed itinerary. For the
finite rows it uses all pairs once. The asymptotic visit bound in plan() uses
the BHI-10 linear switching lists instead. Live bits count the mathematical
controller, not the Python simulator's data structures.
"""

import argparse
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import comb, prod


def complement(word):
    return word.translate(str.maketrans("01", "10"))


def rank_word(word):
    """Zero-based lexicographic address within a weight."""
    w = word.count("1")
    value = 0
    for i, ch in enumerate(word):
        if ch == "1":
            value += comb(len(word) - 1 - i, w)
            w -= 1
    return value


def unrank(n, w, index):
    if not 0 <= w <= n or not 0 <= index < comb(n, w):
        raise ValueError("invalid slice address")
    bits = []
    for i in range(n - 1, -1, -1):
        zero = comb(i, w)
        bit = index >= zero
        bits.append("1" if bit else "0")
        if bit:
            index -= zero
            w -= 1
    return "".join(bits)


@dataclass(frozen=True)
class Row:
    size: int
    targets: tuple

    @property
    def width(self):
        return self.size // len(self.targets)

    @property
    def radix(self):
        return tuple(comb(self.width, w) for w in self.targets)

    def encode(self, x):
        assert len(x) == self.size and x.count("1") == sum(self.targets)
        label, rem = divmod(rank_word(x), prod(self.radix))
        cells = []
        for w, r in zip(self.targets, self.radix):
            rem, idx = divmod(rem, r)
            cells.append(unrank(self.width, w, idx))
        assert rem == 0
        return "".join(cells), label

    def decode(self, u, label):
        assert len(u) == self.size and label >= 0
        value = label
        for j in reversed(range(len(self.targets))):
            cell = u[j * self.width : (j + 1) * self.width]
            assert cell.count("1") == self.targets[j]
            value = value * self.radix[j] + rank_word(cell)
        return unrank(self.size, sum(self.targets), value)


def lengths(n, g, b):
    """Full rows, then an optional short row of h two-bit cells."""
    assert n % 2 == 0 and g >= 2 and b >= 2 * g and b % (2 * g) == 0
    copies, rest = divmod(n, b)
    h = (rest // 2) % g
    return [b] * copies + ([rest - 2 * h] if rest > 2 * h else []), h


def split(sizes, h, weights, g):
    """Return one weight-preserving row code per row, including the short row."""
    assert len(weights) == len(sizes) + bool(h)
    assert 2 * sum(weights) == sum(sizes) + 2 * h
    v = weights[-1] if h else 0
    tail = [2 if j < v - h else 1 if j < v else 0 for j in range(h)]
    base = sum(sizes) // (2 * g) - sum(w // g for w in weights[: len(sizes)])
    residual = [base + (1 - tail[j] if j < h else 0) for j in range(g)]
    order = sorted(range(g), key=lambda j: -residual[j])
    result = []
    cursor = 0
    for n, w in zip(sizes, weights):
        a, r = divmod(w, g)
        target = [a] * g
        for _ in range(r):
            j = order[cursor % g]
            target[j] += 1
            residual[j] -= 1
            cursor += 1
        assert max(target) <= n // g
        result.append(Row(n, tuple(target)))
    assert not any(residual)
    if h:
        result.append(Row(2 * h, tuple(tail)))
    return result


def dimensions(n, depth):
    """All-integer choice of fanout and scratch for fixed recursion depth."""
    if depth < 1 or n < 2 or n % 2:
        raise ValueError("positive depth and even n>=2 required")
    m = n // n.bit_length()
    lo, hi = 1, n + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** (2 * depth + 1) <= m:
            lo = mid
        else:
            hi = mid
    g = max(2, lo)
    divisor = 2 * g ** (depth + 1)
    b = 2 * g * ((n + divisor - 1) // divisor + 1)
    return g, b


def plan(n, depth=1, g=None, b=None):
    """Conservative bit budget along the heaviest branch, including controls."""
    if g is None:
        g, b = dimensions(n, depth)
    assert b % (2 * g) == 0 and b >= 2 * g

    @lru_cache(None)
    def live(m):
        if m <= b:
            return 0, 0
        copies, rest = divmod(m, b)
        h = (rest // 2) % g
        rem = rest - 2 * h
        direct = copies * (b.bit_length() + g * (b // g).bit_length())
        if rem:
            direct += rem.bit_length() + g * (rem // g).bit_length()
        if h:
            direct += (2 * h).bit_length() + 2 * h
        child = (m - 2 * h) // g
        children = [live(child)]
        if h:
            children.append(live(child + 2))
        return direct + max(x for x, _ in children), 1 + max(y for _, y in children)

    meta, num = live(n)
    scratch = min(n, b)
    total = n.bit_length() + scratch + meta
    return dict(
        n=n,
        depth=depth,
        g=g,
        b=b,
        levels=num,
        labels_and_counts=meta,
        scratch=scratch,
        neutral=total,
        bits_per_site=total / n,
        visit_bound=n * (4 + 3 * 8288 + 2 * num * (3 + 3 * 8288)),
    )


class Audit:
    """Log addressed sites also for disabled controls. Every exchange uses a clean bus."""

    def __init__(self, word):
        self.data = list(word)
        self.route = []
        self.charge = 0
        self.cuts = []
        self.live = 0
        self.peak = 0

    def reserve(self, bits):
        self.live += bits
        self.peak = max(self.peak, self.live)
        assert self.live >= 0

    def peek(self, sites):
        return "".join(self.data[i] for i in sites)

    def visit_count(self, sites, flipped=False):
        self.route.extend(sites)
        return self.peek(sites).count("0" if flipped else "1")

    def transfer(self, sites, goal, enabled):
        """The scratch copy steers disjoint optional swaps on a fixed complete graph."""
        assert len(sites) == len(goal)
        self.reserve(len(sites))
        self.route.extend(sites)
        x = self.peek(sites)
        assert x.count("1") == goal.count("1")
        plus = [i for i in range(len(x)) if x[i] == "1" and goal[i] == "0"]
        minus = [i for i in range(len(x)) if x[i] == "0" and goal[i] == "1"]
        selected = {tuple(sorted(pair)) for pair in zip(plus, minus)}
        for i, j in combinations(range(len(x)), 2):
            for z in (sites[i], sites[j], sites[i]):
                self.route.append(z)
                if enabled and (i, j) in selected:
                    old = int(self.data[z])
                    self.data[z] = str(self.charge)
                    self.charge = old
            assert self.charge == 0
        assert self.peek(sites) == goal
        # Scratch and label address update is an injection on the used subspace.
        # A sweep cancels the new scratch copy against the output word.
        self.route.extend(sites)
        self.reserve(-len(sites))


def simulate(word, g=2, b=8):
    """Classical basis replay. Decode from current data, counts and labels only."""
    n = len(word)
    assert (
        n % 2 == 0
        and n >= 2
        and set(word) <= set("01")
        and b >= 2 * g
        and b % (2 * g) == 0
    )
    log = Audit(word)

    def process(sites, enabled):
        m = len(sites)
        if m <= b:
            x = log.peek(sites)
            if enabled:
                assert x.count("1") == m // 2
            log.transfer(sites, complement(x) if enabled else x, enabled)
            return
        sizes, h = lengths(m, g, b)
        chunks = []
        start = 0
        for size in sizes + ([2 * h] if h else []):
            chunks.append(sites[start : start + size])
            start += size
        countbits = sum(len(s).bit_length() for s in chunks)
        log.reserve(countbits)
        weights = [log.visit_count(s) for s in chunks]
        # Disabled branches do not have to satisfy the balancing equations.
        if enabled:
            rows = split(sizes, h, weights, g)
        else:
            rows = [Row(r, (0,) * g) for r in sizes] + (
                [Row(2 * h, (0,) * h)] if h else []
            )
        cols = [[] for _ in range(g)]
        labelbits = sum(g * (r // g).bit_length() for r in sizes) + 2 * h
        log.reserve(labelbits)
        labels = []
        for i, (row, s) in enumerate(zip(rows, chunks)):
            x = log.peek(s)
            u, L = row.encode(x) if enabled else (x, 0)
            bound = g * row.width.bit_length() if i < len(sizes) else 2 * h
            assert L.bit_length() <= bound
            labels.append(L)
            log.transfer(s, u, enabled)
            for j in range(len(row.targets)):
                cols[j].extend(s[j * row.width : (j + 1) * row.width])
        assert sorted(i for col in cols for i in col) == sorted(sites)
        log.cuts.append(
            (
                m,
                tuple(log.peek(s) for s in chunks),
                tuple(labels),
                tuple(log.peek(c) for c in cols),
            )
        )
        for col in cols:
            if enabled:
                assert 2 * log.peek(col).count("1") == len(col)
            process(col, enabled)
        for i, (row, s) in enumerate(zip(rows, chunks)):
            v = log.peek(s)
            if enabled:
                x = row.decode(complement(v), labels[i])
                u, L = row.encode(x)
                assert (u, L) == (complement(v), labels[i])
                labels[i] -= L
                log.transfer(s, complement(x), True)
            else:
                log.transfer(s, v, False)
        assert not any(labels)
        log.reserve(-labelbits)
        for i, s in enumerate(chunks):
            weights[i] -= log.visit_count(s, enabled)
        assert not any(weights)
        log.reserve(-countbits)

    whole = list(range(n))
    log.reserve(n.bit_length())
    weight = log.visit_count(whole)
    process(whole, weight == n // 2)
    weight -= log.visit_count(whole)
    log.reserve(-n.bit_length())
    assert weight == log.charge == log.live == 0
    assert log.peek(whole) == (complement(word) if word.count("1") == n // 2 else word)
    assert log.peak <= plan(n, g=g, b=b)["neutral"]
    return log


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true")
    parser.add_argument("--word", default="1111111100000000")
    parser.add_argument("--fanout", type=int, default=2)
    parser.add_argument("--block", type=int, default=8)
    args = parser.parse_args()
    if args.table:
        from tolerance import table

        table(plan(2**k, d) for k in (12, 18, 24, 30, 36, 48, 60) for d in (1, 2, 3))
    else:
        trace = simulate(args.word, args.fanout, args.block)
        for cut in trace.cuts:
            print("Encoded cut", cut)
        print(
            "Output",
            "".join(trace.data),
            "visits",
            len(trace.route),
            "peak neutral bits",
            trace.peak,
        )
        print(plan(len(trace.data), g=args.fanout, b=args.block))
