"""BHI-10. Charge implications and orthogonal reduced carrier supports.
Each vertex of a support graph is a two-way class of a carrier wire.
Only necessary conditions for coherent schedules are computed.
"""

import numpy as np

ROUTES = ("012131210", "012345132543210", "0123456743625176543210")


def constraints(route, full=False):
    n = max(route) + 1
    x = np.array([i for i in range(1 << n) if full or abs(i.bit_count() - n // 2) <= 1])
    y = np.array(
        [int(i) ^ ((1 << n) - 1) if int(i).bit_count() == n // 2 else i for i in x]
    )

    def union(p, q):
        parent = list(range(2 << n))

        def root(i):
            while i != parent[i]:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for a, b in zip(x & p, y & q):
            parent[root(a)] = root((1 << n) + b)
        labels = {}
        return np.array([labels.setdefault(root(a), len(labels)) for a in x & p])

    parts = []
    values = []

    def wire(i=None, j=None, init=None):
        if init is not None:
            p = np.arange(x.size)
            v = init
        else:
            p = union(
                sum(1 << a for a in set(route[: i + 1])),
                sum(1 << a for a in set(route[j:])),
            )
            v = np.full(x.size, -1)
        parts.append(p)
        values.append(v)
        return len(parts) - 1

    def memory(i):
        if i in (0, len(route)):
            parts.append(np.zeros(x.size, dtype=int))
            values.append(np.zeros(x.size, dtype=int))
            return len(parts) - 1
        return wire(i - 1, i)

    m = [memory(i) for i in range(len(route) + 1)]
    b = [wire(init=(x >> i) & 1) for i in range(n)]
    visits = []
    for t, i in enumerate(route):
        d = (
            wire(t, route.index(i, t + 1))
            if i in route[t + 1 :]
            else wire(init=(y >> i) & 1)
        )
        visits.append((m[t], b[i], m[t + 1], d))
        b[i] = d
    return x, y, m, visits, parts, np.array(values)


def force(visits, parts, v):
    """-1 means still unknown. The rules also hold for fractional occupations."""
    changed = True
    while changed:
        changed = False
        for row in visits:
            c = v[list(row)].copy()
            c[2:] = np.where(c[2:] < 0, -1, 1 - c[2:])
            for z in (0, 1):
                num = (c == z).sum(axis=0)
                if (num > 2).any():
                    raise ValueError("impossible charge")
                for a, i in enumerate(row):
                    hits = (num == 2) & (c[a] < 0)
                    if not hits.any():
                        continue
                    new = (1 - z) if a < 2 else z
                    mask = np.isin(parts[i], parts[i][hits])
                    if np.any(v[i][mask] == 1 - new):
                        raise ValueError("incompatible wire")
                    changed |= bool(np.any(v[i][mask] < 0))
                    v[i][mask] = new


def graphs(route, full=False):
    x, y, m, visits, p, v = constraints(route, full)
    force(visits, p, v)

    def unequal(h):
        return (h[:, None] - h[None, :]) ** 2 == 1

    def different(h):
        return (h[:, None] >= 0) & (h[None, :] >= 0) & unequal(h)

    def equal(h):
        return (h[:, None] >= 0) & (h[:, None] == h[None, :])

    bad = [different(h) for h in v]
    changed = True
    while changed:
        changed = False
        for a, b, c, d in visits:
            for i, j, k, l in ((a, b, c, d), (c, d, a, b)):
                extra = equal(v[j]) & (bad[k] | bad[l]) & ~bad[i]
                if not extra.any():
                    continue
                u, w = np.where(extra)
                g = np.zeros((max(p[i]) + 1,) * 2, dtype=bool)
                g[p[i][u], p[i][w]] = True
                if np.trace(g) > 0:
                    raise ValueError("identical and orthogonal carrier")
                bad[i] |= g[p[i][:, None], p[i][None, :]]
                changed = True
    for i in m:
        idx = np.unique(p[i], return_index=True)[1]
        yield x[idx], v[i, idx], bad[i][np.ix_(idx, idx)]


def witness(route, full=False):
    """Greedy lower bound only. Report word representatives of a clique."""
    best = (0, 0, 0, [])
    for t, (x, h, adj) in enumerate(graphs(tuple(map(int, route)), full)):
        for sector in (0, 1, -1):
            group = np.where(h == sector)[0] if sector != -1 else np.arange(len(x))
            for start in group:
                chosen = [start]
                remain = group[adj[start, group]]
                while len(remain):
                    i = remain[np.argmax(adj[np.ix_(remain, remain)].sum(axis=0))]
                    chosen.append(i)
                    remain = remain[adj[i, remain]]
                bound = len(chosen) if sector != -1 else (len(chosen) + 1) // 2
                if bound > best[0]:
                    best = (bound, t, sector, [int(z) for z in x[chosen]])
    return best


# Each entry represents the conservation equation at one visit for the
# positive word minus that for the negative word. Sites and visits are
# zero based. The same integer certificate works for all four survivors.
DUAL = [
    (2, 26, 14),
    (3, 50, 14),
    (4, 98, 30),
    (7, 114, 142),
    (8, 114, 142),
    (12, 114, 142),
    (13, 114, 142),
    (16, 61, 30),
    (17, 13, 30),
    (18, 13, 25),
]
LAST = {"01234567" + s + "76543210" for s in ("25163", "26153", "35162", "36152")}


def dual(route):
    from collections import Counter

    x, _, _, visits, parts, values = constraints(tuple(map(int, route)))
    coeff = Counter()
    rhs = 0
    for t, positive, negative in DUAL:
        for word, sign in [(positive, 1), (negative, -1)]:
            u = int(np.where(x == word)[0][0])
            for i, c in zip(visits[t], (sign, sign, -sign, -sign)):
                if values[i, u] >= 0:
                    rhs -= int(values[i, u]) * c
                else:
                    coeff[i, int(parts[i][u])] += c
    return rhs, sum(max(a, 0) for a in coeff.values())


def combined(route):
    """True means not yet excluded by the interval tests.
    Sum the conservation laws and cancel internal wires before forcing.
    """
    _, _, _, vis, parts, v = constraints(tuple(map(int, route)))
    force(vis, parts, v)

    def group(selected):
        pos, neg = set(), set()
        for t in selected:
            a, b, j, k = vis[t]
            pos.update((a, b))
            neg.update((j, k))
        return sorted(pos - neg), sorted(neg - pos)

    t = len(route)
    rows = [
        group([*range(j, i), *range(t - i, t - j)])
        for i in range(1, 9)
        for j in range(i)
    ]
    rows.extend(group(range(j, i + 1)) for i in range(t) for j in range(i))
    changed = True
    while changed:
        changed = False
        for a, b in rows:
            assert len(a) == len(b)
            f = v[a + b]
            f[len(a) :] = np.where(f[len(a) :] < 0, -1, 1 - f[len(a) :])
            for z in [1, 0]:
                s = (f == z).sum(axis=0)
                if (s > len(a)).any():
                    return False
                saturated = s == len(a)
                if not saturated.any():
                    continue
                for i in np.where((saturated & (f < 0)).any(axis=1))[0]:
                    w = (a + b)[i]
                    mask = saturated & (f[i] < 0)
                    h = 1 - z if i < len(a) else z
                    ids = np.isin(parts[w], parts[w][mask])
                    if (v[w][ids] == 1 - h).any():
                        return False
                    changed |= bool((v[w][ids] == -1).any())
                    v[w][ids] = h
    return True


def sweeps(binary):
    from subprocess import check_output

    candidates = check_output([binary, "sweeps"], text=True).splitlines()
    assert len(candidates) == 606 and sum(len(r) == 20 for r in candidates) == 24
    remaining = {r for r in candidates if combined(r)}
    assert remaining == LAST
    for r in sorted(remaining):
        rhs, bound = dual(r)
        print(r, "requires", rhs, "at most", bound, flush=True)
        assert rhs - bound == 2
    print("Every shorter middle excluded after the general 19-visit bound.")


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        sweeps(sys.argv[1])
    for route in ROUTES:
        for full in (False, True):
            print(route, "all" if full else "promise", witness(route, full), flush=True)
