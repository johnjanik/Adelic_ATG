"""Exact certificate replay for the BHI-11 eight-site search. No LP dependency."""

import argparse
import collections
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORDS = [w for w in range(256) if 3 <= w.bit_count() <= 5]
GOAL = [w ^ 255 if w.bit_count() == 4 else w for w in WORDS]


@lru_cache(None)
def labels(prefix, suffix):
    """Connected components of the bipartite input-output restriction graph."""
    edges = [(x & prefix, 256 + (y & suffix)) for x, y in zip(WORDS, GOAL)]
    graph = collections.defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    part = {}
    for v in graph:
        if v in part:
            continue
        todo = [v]
        while todo:
            u = todo.pop()
            if u not in part:
                part[u] = v
                todo.extend(graph[u])
    return tuple(part[a] for a, b in edges)


def equations(route):
    """Columns represent two-way classes. 0 and 1 denote boundary constants."""
    assert len(route) == 21 and set(route) == set("01234567")
    prefix = [sum(1 << int(z) for z in set(route[: i + 1])) for i in range(len(route))]
    suffix = [sum(1 << int(z) for z in set(route[i:])) for i in range(len(route))]

    def internal(i, j, site):
        offset = 512 * (1 + 2 * i + site)
        return [offset + u for u in labels(prefix[i], suffix[j])]

    carrier = [0] * len(WORDS)
    sites = {z: [(w >> int(z)) & 1 for w in WORDS] for z in set(route)}
    rows = []
    for i, z in enumerate(route):
        next_carrier = internal(i, i + 1, 0) if i + 1 < len(route) else [0] * len(WORDS)
        j = route.find(z, i + 1)
        next_site = internal(i, j, 1) if j >= 0 else [(w >> int(z)) & 1 for w in GOAL]
        rows.extend(zip(carrier, sites[z], next_carrier, next_site))
        carrier = next_carrier
        sites[z] = next_site
    return rows


def margin(rows, cert):
    """If lhs = rhs were feasible in the unit cube, rhs - max(lhs) would be <=0."""
    co = collections.defaultdict(int)
    for i, w in cert:
        a, b, c, d = rows[i]
        co[a] += w
        co[b] += w
        co[c] -= w
        co[d] -= w
    return -co[1] - sum(v for j, v in co.items() if j > 1 and v > 0)


def bank():
    result = []
    for line in (HERE / "certificates.txt").read_text().splitlines():
        cert = [tuple(map(int, pair.split("="))) for pair in line.split()]
        assert all(0 <= i < 21 * 182 and w for i, w in cert)
        result.append(cert)
    return result


def verify(search=None, assign=False):
    if not __debug__:
        raise RuntimeError("Run Python without -O to retain assertions")
    records = HERE / "survivors.txt"
    proofs = bank()
    if assign:
        assert search is not None
        lines = []
        for r in sorted(search.read_text().splitlines()):
            rows = equations(r)
            ix = next(j for j, c in enumerate(proofs) if margin(rows, c) > 0)
            lines.append(f"{r} {ix}")
        assert len(lines) == 3125
        records.write_text("\n".join(lines) + "\n")
    pairs = [line.split() for line in records.read_text().splitlines()]
    orders = [r for r, j in pairs]
    assert len(orders) == len(set(orders)) == 3125
    if search is not None:
        assert sorted(search.read_text().splitlines()) == sorted(orders)
    for r, j in pairs:
        assert 0 <= int(j) < len(proofs)
        assert margin(equations(r), proofs[int(j)]) > 0, r
    print(
        f"{len(pairs)} distinct orders excluded by {len(set(j for r, j in pairs))} integer certificates."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "search", type=Path, nargs="?", help="combined stdout of routes.cpp"
    )
    parser.add_argument(
        "--assign",
        action="store_true",
        help="rebuild survivor-to-certificate index from a complete search",
    )
    args = parser.parse_args()
    verify(args.search, args.assign)
