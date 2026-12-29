"""BHI-13. Streaming prefix transfers, explicit cleanup, and analytic budgets."""

import argparse
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tolerance"))
from blocks import Audit, complement
from tolerance import table


def shape(n, g):
    """Contiguous even columns differing by at most two."""
    m, r = divmod(n // 2, g)
    return [2 * (m + (i < r)) for i in range(g)]


def flow(lengths, weights):
    """Acyclic fixed order determined solely by the saved column counts."""
    debt = [w - c // 2 for c, w in zip(lengths, weights)]
    assert sum(debt) == 0
    edges = []
    for i in range(len(debt)):
        while debt[i] > 0:
            k = next(j for j, x in enumerate(debt) if x < 0)
            t = min(debt[i], -debt[k])
            edges.append((i, k, t))
            debt[i] -= t
            debt[k] += t
    assert not any(debt) and len(edges) < len(lengths)
    return edges


def step(row, time, edges, sums, stops, reverse=False):
    """One row of the prefix sweep. Time starts at one. Reverse on unbarred bits."""
    assert time >= 1
    x = list(row)
    for e in reversed(range(len(edges))) if reverse else range(len(edges)):
        i, k, target = edges[e]
        if stops[e] and stops[e] < time:
            continue
        assert max(i, k) < len(row)
        if reverse:
            assert stops[e] in (0, time)
            x[i], x[k] = x[k], x[i]
            if stops[e]:
                assert sums[e] == target
                stops[e] = 0
            sums[e] -= int(x[i]) - int(x[k])
        else:
            assert not stops[e] and sums[e] < target
            sums[e] += int(x[i]) - int(x[k])
            x[i], x[k] = x[k], x[i]
            if sums[e] == target:
                stops[e] = time
    return "".join(x)


def balance(columns):
    """Top-level logical transfer with its stopping positions."""
    lengths = list(map(len, columns))
    assert lengths == sorted(lengths, reverse=True)
    edges = flow(lengths, [c.count("1") for c in columns])
    sums = [0] * len(edges)
    stops = sums.copy()
    out = [""] * len(columns)
    for t in range(1, max(lengths) + 1):
        row = "".join(c[t - 1] for c in columns if t <= len(c))
        for i, bit in enumerate(step(row, t, edges, sums, stops)):
            out[i] += bit
    assert all(stops) and sums == [e[2] for e in edges]
    assert all(2 * c.count("1") == len(c) for c in out)
    return out, edges, stops


def fanout(n, depth):
    """Smallest integer g >= 2 with 2*g**(depth+1) >= n."""
    lo, hi = 2, max(2, n // 2)
    while lo < hi:
        mid = (lo + hi) // 2
        if 2 * mid ** (depth + 1) >= n:
            hi = mid
        else:
            lo = mid + 1
    return lo


def cost_per_frame(n, g):
    width = n.bit_length()
    return g * width + (g - 1) * (2 * width + 1)


def plan(n, depth=2, g=None):
    if n < 2 or n % 2 or depth < 1 or (g is not None and g < 2):
        raise ValueError("positive even n, positive depth and fanout at least 2")
    g = fanout(n, depth) if g is None else g

    @lru_cache(None)
    def budget(size):
        if size <= 2 * g:
            return size, 0
        small, rest = divmod(size // 2, g)
        children = [budget(2 * small)]
        if rest:
            children.append(budget(2 * small + 2))
        frame = cost_per_frame(size, g)
        return frame + max(g, max(x for x, _ in children)), 1 + max(
            y for _, y in children
        )

    space, levels = budget(n)
    return dict(
        n=n,
        depth=depth if g == fanout(n, depth) else levels,
        g=g,
        levels=levels,
        neutral=space + n.bit_length(),
        over_sqrt=(space + n.bit_length()) / n**0.5,
        visit_bound=n * (4 + 3 * 8288 + 2 * levels * (3 + 3 * 8288)),
    )


def simulate(word, g=3):
    """One basis word. Diagnostic traces do not steer the controller."""
    n = len(word)
    if n < 2 or n % 2 or set(word) - set("01") or g < 2:
        raise ValueError("need an even binary word and fanout at least 2")
    log = Audit(word)

    def process(sites, enabled):
        size = len(sites)
        if size <= 2 * g:
            x = log.peek(sites)
            if enabled:
                assert x.count("1") == size // 2
            log.transfer(sites, complement(x) if enabled else x, enabled)
            return
        lengths = shape(size, g)
        columns = []
        start = 0
        for length in lengths:
            columns.append(sites[start : start + length])
            start += length
        frame = cost_per_frame(size, g)
        log.reserve(frame)
        weights = [log.visit_count(c) * enabled for c in columns]
        edges = flow(lengths, weights) if enabled else []
        sums = [0] * len(edges)
        stops = sums.copy()

        def visit_row(t, backward):
            active = [c[t - 1] for c in columns if t <= len(c)]
            raw = log.peek(active)
            row = complement(raw) if backward else raw
            goal = step(row, t, edges, sums, stops, backward)
            log.transfer(active, complement(goal) if backward else goal, enabled)
            assert all(-size <= x <= size for x in sums)

        for t in range(1, lengths[0] + 1):
            visit_row(t, False)
        assert all(stops) and sums == [e[2] for e in edges]
        if enabled:
            assert all(log.peek(c).count("1") * 2 == len(c) for c in columns)
            log.cuts.append(
                (
                    size,
                    tuple(weights),
                    tuple(edges),
                    tuple(stops),
                    tuple(log.peek(c) for c in columns),
                )
            )
        for c in columns:
            process(c, enabled)
        for t in range(lengths[0], 0, -1):
            visit_row(t, True)
        assert not any(sums + stops)
        for i, c in enumerate(columns):
            weights[i] -= log.visit_count(c, flipped=True) * enabled
        assert not any(weights)
        log.reserve(-frame)

    sites = list(range(n))
    log.reserve(n.bit_length())
    count = log.visit_count(sites)
    process(sites, count == n // 2)
    count -= log.visit_count(sites)
    log.reserve(-n.bit_length())
    assert count == log.charge == log.live == 0
    assert log.peek(sites) == (complement(word) if word.count("1") * 2 == n else word)
    assert log.peak == plan(n, g=g)["neutral"]
    return log


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--word", default="1111111100000000")
    parser.add_argument("--fanout", type=int, default=3)
    parser.add_argument("--table", action="store_true")
    args = parser.parse_args()
    if args.table:
        table(
            plan(2**k, d)
            for k in (12, 18, 24, 30, 36, 48, 60, 90)
            for d in (1, 2, 3, 5)
        )
    else:
        trace = simulate(args.word, args.fanout)
        for cut in trace.cuts:
            print("Size, weights, transfers, stops, columns", cut)
        print(
            "Output",
            "".join(trace.data),
            "visits",
            len(trace.route),
            "neutral bits",
            trace.peak,
        )
