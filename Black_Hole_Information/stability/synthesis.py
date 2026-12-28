"""BHI-09. Optional exact neutral-state search after the charge test.
Compile cuts.cpp and pass the executable's path. Requires python-sat.
All schedules use zero-based site addresses. No limit on conflicts.
"""

import argparse
from functools import lru_cache
from itertools import combinations
from subprocess import check_output
from pysat.formula import IDPool
from pysat.solvers import Solver


ALL_WORDS = False


def cases(n):
    P = [u for u in range(1 << n) if ALL_WORDS or abs(u.bit_count() - n // 2) <= 1]
    return P, [u ^ ((1 << n) - 1) if u.bit_count() == n // 2 else u for u in P]


@lru_cache(None)
def groups(n, a, b):
    # Union-find on prefix and suffix classes of the same experiment.
    x, y = cases(n)
    parent = list(range(2 << n))

    def find(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for u, v in zip(x, y):
        parent[find(u & a)] = find((v & b) + (1 << n))
    labels = {}
    out = tuple(labels.setdefault(find(u & a), len(labels)) for u in x)
    return out, len(labels)


def setup(s, n):
    x, y = cases(n)

    def seen(s):
        a = 0
        out = []
        for i in s:
            a |= 1 << i
            out.append(a)
        return out

    left = seen(s)
    right = seen(s[::-1])[::-1]
    rows = []
    free = 2

    def wire(t, j):
        nonlocal free
        p, num = groups(n, left[t], right[j])
        free += num
        return tuple(i + free - num for i in p)

    c = (-1,) * len(x)
    data = [tuple(1 if w >> i & 1 else -1 for w in x) for i in range(n)]
    for t, i in enumerate(s):
        d = wire(t, t + 1) if t + 1 < len(s) else (-1,) * len(x)
        v = (
            wire(t, s.index(i, t + 1))
            if i in s[t + 1 :]
            else tuple(1 if w >> i & 1 else -1 for w in y)
        )
        rows.extend(zip(c, data[i], d, v))
        c = d
        data[i] = v
    return rows


def feasible(s, n, solver):
    """One charge bit per wire component. No bound on neutral states yet."""
    with Solver(name=solver, bootstrap_with=[[1]]) as sat:
        for a, b, c, d in setup(s, n):
            for i, j, k, l in ((a, b, c, d), (c, d, a, b)):
                for clause in [[-i, k, l], [-j, k, l], [-i, -j, k], [-i, -j, l]]:
                    if not sat.add_clause(clause, no_return=False):
                        return False
        return sat.solve()


def discover(s, m, solver):
    """Solve for carrier colors up to independent relabeling on each wire."""
    n = max(s) + 1
    rows = setup(s, n)
    z = len(cases(n)[0])
    lv = len(s)
    start, finish = -10000, -10001
    v = IDPool(start_from=max(abs(t) for r in rows for t in r) + 1).id
    start = -v("start")
    finish = -v("finish")
    rows = [
        (a if a != -1 else start, b, c if c != -1 else finish, d) for a, b, c, d in rows
    ]
    col = {}

    def eq(a, b):
        return 1 if a == b else v(("eq", min(a, b), max(a, b)))

    def build():
        yield [1]
        yield [-start]
        yield [-finish]
        for a, b, c, d in rows:
            for u, vv, w, z1 in ((a, b, c, d), (c, d, a, b)):
                yield [-u, w, z1]
                yield [-vv, w, z1]
                yield [-u, -vv, w]
                yield [-u, -vv, z1]
        # Use a canonical order of first appearance within each charge.
        for i in range(lv + 1):
            group = (
                list(dict.fromkeys(row[0] for row in rows[i * z : (i + 1) * z]))
                if i < lv
                else [finish]
            )
            prev = {}
            for l, u in enumerate(group):
                c = col[u] = [v((u, b)) for b in range(min(m, l + 1))]
                yield c
                for a, b in combinations(c, 2):
                    yield [-a, -b]
                for h in (0, 1):
                    for b, x in enumerate(c):
                        choose = u if h else -u
                        if b:
                            yield [-choose, -x, prev[h, b - 1]]
                    for b, x in reversed(list(enumerate(c))):
                        now = v(("seen", u, h, b))
                        old = prev.get((h, b), -1)
                        yield [-now, old, choose]
                        yield [-now, old, x]
                        yield [-old, now]
                        yield [-x, -choose, now]
                        prev[h, b] = now
                for w in group[:l]:
                    e = eq(u, w)
                    yield [-e, u, -w]
                    yield [-e, -u, w]
                    for a, b in zip(col[w], col[u]):
                        yield [-e, -a, b]
                        yield [-e, -b, a]
                        yield [e, -a, -b, u, w]
                        yield [e, -a, -b, -u, -w]
        # Enforce local determinism both ways. All partial injections
        # extend to a full permutation within each occupation sector.
        for i in range(lv):
            for r, l in combinations(set(rows[i * z : (i + 1) * z]), 2):
                a, b, c, d = r
                u, w, g, h = l
                for e, j, x, y in (
                    (eq(a, u), eq(c, g), b, w),
                    (eq(c, g), eq(a, u), d, h),
                ):
                    if x == y:
                        yield [-e, j]
                    elif x != -y:
                        yield [-e, x, y, j]
                        yield [-e, -x, -y, j]
                # charge conservation implies equal bits if equal in/out carrier

    with Solver(name=solver, bootstrap_with=build()) as sat:
        ok = sat.solve()
        if not ok:
            return ok
        mod = set(sat.get_model())
        code = {
            u: m * (u in mod) + next(j for j, x in enumerate(l) if x in mod)
            for u, l in col.items()
        }

        def address(c, x):
            return 2 * code[c] + (x in mod)

        prog = []
        for i in range(lv):
            gate = {}
            for a, b, c, d in rows[i * z : (i + 1) * z]:
                u = address(a, b)
                w = address(c, d)
                assert u not in gate or gate[u] == w
                gate[u] = w
            assert len(set(gate.values())) == len(gate)
            for l in range(3):
                sec = set(j for j in range(4 * m) if j // (2 * m) + j % 2 == l)
                gate.update(
                    zip(sorted(sec - set(gate)), sorted(sec - set(gate.values())))
                )
            prog.append(tuple(gate[j] for j in range(4 * m)))
        for x, y in zip(*cases(n)):
            a = x
            c = 0
            for i, g in zip(s, prog):
                z = a >> i & 1
                c, b = divmod(g[c * 2 + z], 2)
                if z != b:
                    a ^= 1 << i
            assert (a, c) == (y, 0)
        return prog


def audit(binary, solver):
    for n, t, m, survive, actual, example in [
        (4, 9, 3, 9, 9, "012131210"),
        (6, 15, 8, 471, 13, "012345132543210"),
    ]:
        out = check_output([binary, str(n), str(t)], text=True)
        print(out.splitlines()[-1], flush=True)
        paths = [
            tuple(map(int, line.split()[1]))
            for line in out.splitlines()
            if line.startswith("survives")
        ]
        assert len(paths) == survive and all(len(s) == t for s in paths)
        paths = [s for s in paths if feasible(s, n, solver)]
        if not ALL_WORDS:
            assert len(paths) == actual
        elif n == 6:
            m, example = 9, "012345142543210"
        print(solver, "integral routes", len(paths), flush=True)
        for s in paths:
            short = discover(s, m - 1, solver)
            if short is not False:
                raise AssertionError((s, short))
            print(
                "excluded", m - 1, "neutral states on", "".join(map(str, s)), flush=True
            )
        print("No smaller neutral register at", t, "visits.", flush=True)
        if solver == "cadical195" and not ALL_WORDS:
            assert discover(tuple(map(int, example)), m, solver)
            print("Synthesized and replayed a witness at", m, "states", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", help="path to cuts executable, including ./ if local")
    parser.add_argument(
        "--solver",
        choices=("cadical195", "minisat22", "glucose42"),
        default="cadical195",
    )
    parser.add_argument(
        "--all-words",
        action="store_true",
        help="also require identity and clean return on unused words, before sign",
    )
    args = parser.parse_args()
    ALL_WORDS = args.all_words
    audit(args.binary, args.solver)
