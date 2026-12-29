"""BHI-11. Necessary orthogonality tests on joint carrier/site reductions."""

from itertools import combinations
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "resources"))
import carrier

ORDER = carrier.ROUTES[-1]


def close_edges(route=ORDER, full=False, width=2):
    seq = tuple(map(int, route))
    x, y, mem, visits, p, v = carrier.constraints(seq, full)
    carrier.force(visits, p, v)
    n = max(seq) + 1
    size = len(x)
    charge = np.array([int(w).bit_count() for w in x])
    subsets = [s for k in range(width + 1) for s in combinations(range(n), k)]

    def pairwise(a, b):
        return a[:, None] & b[None, :]

    same = [pairwise(z >= 0, z >= 0) & (z[:, None] == z[None, :]) for z in v]
    opposite = [pairwise(z == 0, z == 1) | pairwise(z == 1, z == 0) for z in v]
    wires = [visits[seq.index(j)][1] for j in range(n)]
    bad = {}
    parts = {}
    edges = []
    for t, carrier_wire in enumerate(mem):
        f = sum(1 << i for i in set(seq[:t]))
        g = sum(1 << i for i in set(seq[t:]))
        for s in subsets:
            # The enlarged restrictions include any as yet untouched or already final sites.
            extra = sum(1 << i for i in s)
            a, b = x & (f | extra), y & (g | extra)
            # Saturating under both equalities generates the joint two-way relation.
            groups = []
            for arr in (a, b):
                if len(np.unique(arr)) == size:
                    continue
                order = np.argsort(arr)
                start = np.r_[0, np.flatnonzero(np.diff(arr[order])) + 1]
                groups.append((order, start, np.unique(arr, return_inverse=True)[1]))
            parts[t, s] = groups
            inside = [carrier_wire] + [wires[i] for i in s]
            outside = [wires[i] for i in range(n) if i not in s]
            lo = np.maximum((v[inside] == 1).sum(0), charge - (v[outside] != 0).sum(0))
            hi = np.minimum((v[inside] != 0).sum(0), charge - (v[outside] == 1).sum(0))
            disjoint = lo[:, None] > hi[None, :]
            adj = disjoint | disjoint.T
            for i in inside:
                adj |= opposite[i]
            # Equal pure complement and distinct global words force orthogonality.
            if outside:
                fixed = np.logical_and.reduce([same[i] for i in outside])
                np.fill_diagonal(fixed, False)
                adj |= fixed
            bad[t, s] = adj
            # Orthogonality propagates to supersets. The reverse needs a common pure bit.
            for i in s:
                sub = tuple(j for j in s if i != j)
                edges.append(((t, sub), (t, s), same[wires[i]]))
            if t and seq[t - 1] in s:
                edges.append(((t - 1, s), (t, s), None))
        if t < len(seq):
            wires[seq[t]] = visits[t][3]
    dirty = set(bad)
    while dirty:
        for key in dirty:
            adj = bad[key]
            while True:
                before = adj.sum()
                for order, starts, ix in parts[key]:
                    block = np.logical_or.reduceat(adj[order], starts, axis=0)[ix]
                    adj |= block | block.T
                if adj.trace():
                    raise ValueError(f"identical and orthogonal at {key}")
                if adj.sum() == before:
                    break
        nxt = set()
        for a, b, mask in edges:
            if a in dirty and np.any(bad[a] & ~bad[b]):
                bad[b] |= bad[a]
                nxt.add(b)
            if b in dirty:
                inc = bad[b] & ~bad[a]
                if mask is not None:
                    inc &= mask
                if inc.any():
                    bad[a] |= inc
                    nxt.add(a)
        dirty = nxt
    return x, v[mem], bad


def witness(full=False, width=2):
    x, h, bad = close_edges(full=full, width=width)
    best = (0, 0, -1, [])
    for t, z in enumerate(h):
        adj = bad[t, ()]
        for sector in (0, 1, -1):
            group = np.where(z == sector)[0] if sector != -1 else np.arange(len(x))
            for start in group:
                chosen = [start]
                remain = group[adj[start, group]]
                while len(remain):
                    i = remain[np.argmax(adj[np.ix_(remain, remain)].sum(axis=0))]
                    chosen.append(i)
                    remain = remain[adj[i, remain]]
                bound = len(chosen) if sector != -1 else (len(chosen) + 1) // 2
                if bound > best[0]:
                    best = (bound, t, sector, [int(w) for w in x[chosen]])
    count = sum(int(a.sum()) // 2 for (t, s), a in bad.items() if not s)
    return best, count


if __name__ == "__main__":
    for full in [False, True]:
        for width in (1, 2):
            print("all" if full else "promise", width, witness(full, width), flush=True)
