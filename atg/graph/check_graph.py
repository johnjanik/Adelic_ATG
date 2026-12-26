"""Exhaustive finite checks for Adelic ATG note 29."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import gcd

from graph import agreement, lift, parity, probe


def exchange_test():
    """Compare the unmarked inclusion, Cartesian graph support and scalar tests."""
    def event(a, b):
        return tuple(tuple(sorted((a % p, b % p))) for p in (2, 3))

    def exchange(a, b):
        # Keep the ternary digits and interchange the two parities.
        return (4*a + 3*b) % 6, (4*b + 3*a) % 6

    def unordered(f):
        for a, b in product(range(6), repeat=2):
            c, d = exchange(a, b)
            if event(f[a], f[b]) != event(f[c], f[d]):
                return False
        return True

    def graph_product(f):
        # The graph is contained in the product of these two projections.
        sizes = [len({(i % p, v % p) for i, v in enumerate(f)}) for p in (2, 3)]
        return sizes[0] * sizes[1] == 6

    def passes(f, scalars):
        return all(f[c*x % 6] == c*f[x] % 6 for c in scalars for x in range(6))

    count = Counter()
    for f in permutations(range(6)):
        local = unordered(f)
        assert local == graph_product(f)
        if passes(f, [3, 4]):  # CRT idempotents, with zero on the other site
            assert local
        hom = passes(f, range(6))
        assert hom == all(f[i] == i*f[1] % 6 for i in range(6))
        count[local, hom] += 1
    assert count == {(False, False): 708, (True, False): 10, (True, True): 2}

    # Verify (2) on all Boolean functions on the two-prime space.
    for f in product(range(2), repeat=6):
        one = any(all(f[x] == f[x % p] for x in range(6)) for p in (2, 3))
        test = all(f[x] + f[y] == sum(f[t] for t in exchange(x, y))
                   for x, y in product(range(6), repeat=2))
        assert test == one
    print("Modulus 6   720 permutations, 12 local, 2 homogeneous. All 64 indicators checked.")


def pooling_test():
    # Two records of two ternary fields. Membership of repeated outputs
    # in the pooled algebra must hold for every permutation of the four inputs.
    records = list(product(range(3), repeat=2))
    pooled = [tuple(sorted(u + v)) for u in records for v in records]
    keys = {word: i for i, word in enumerate(sorted(set(pooled)))}
    classes = [keys[word] for word in pooled]
    def passes(f):
        seen = {}
        for i, c in enumerate(classes):
            u, v = divmod(i, 9)
            o = classes[9*f[u] + f[v]]
            if seen.setdefault(c, o) != o:
                return False
        return True
    total = 0
    for f in permutations(range(9)):
        if passes(f):
            total += 1
            # Recover the same one-field map from the diagonal tuples.
            pi = [records[f[4*i]][0] for i in range(3)]
            assert sorted(pi) == [0, 1, 2]
            for (x, y), out in zip(records, f):
                assert sorted(records[out]) == sorted((pi[x], pi[y]))
    assert total == 48
    print("Pooled records   All 9! permutations tested, 48 preserve pooled multisets.")


def group_test():
    # Exhaust the subgroups of the unit group modulo 15.
    units = [x for x in range(15) if gcd(x, 15) == 1]
    subgroups = products = 0
    for bits in product(range(2), repeat=len(units)):
        h = {x for x, bit in zip(units, bits) if bit}
        if 1 not in h or any(a*b % 15 not in h for a in h for b in h):
            continue
        subgroups += 1
        factors = len(h) == len({x % 3 for x in h}) * len({x % 5 for x in h})
        invariant = all(((x in h and y in h) ==
                         ((10*x + 6*y) % 15 in h and (6*x + 10*y) % 15 in h))
                        for x, y in product(range(15), repeat=2))
        assert invariant == factors
        products += int(factors)
    assert (subgroups, products) == (8, 6)
    print("Modulus 15   All 8 unit subgroups checked, 6 pass the unordered test.")


def shift_test():
    for m in range(2, 91):
        for residue, step in product(range(m), (1, 2, 20)):
            a, b = probe(m, residue, step)
            assert b < a < 2*b and gcd(a, b) == 1
            assert (a % m, b % m) == (residue, 1)
    assert probe(6, 2) == (8, 7)
    for h in range(1, 6):
        m = 2 * 3**h
        def route(x, z, a, b):
            return tuple(b*t % m for t in parity(a*x, a*z, h))
        hits = sum(route(x, z, 8, 7) == route(x, z, 7, 8)
                   for x, z in product(range(m), repeat=2))
        assert Fraction(hits, m*m) == agreement(h)[0]
    for k in range(1, 8):
        error = min(abs(Fraction(1, 2) - Fraction(j, 3**k)) for j in range(3**k + 1))
        assert 1 - Fraction(2, 3)*error == agreement(1, k)[2]
    print("Rational probes through modulus 90 and parity agreement through 5 digits passed.")


def lift_test(p, digits, k, group="principal"):
    m = p**digits
    if group == "sign":
        units = {1, m - 1}
    else:
        units = set(range(1, m, p if group == "principal" else p**2))
    domain = range(m)
    tables = []
    for d in range(1, digits + 1):
        mod = p**d
        table = {x: lift(p, d, *x, group=group)
                 for x in product(range(mod), repeat=1+k)}
        assert len(set(table.values())) == len(table)
        assert all(x[1:] == y[1:] for x, y in table.items())
        if tables:
            prev = mod // p
            for x, y in table.items():
                assert tables[-1][tuple(w % prev for w in x)] == tuple(w % prev for w in y)
        tables.append(table)
    for x, y in tables[-1].items():
        for a in domain:
            assert tables[-1][tuple(a*t % m for t in x)] == tuple(a*t % m for t in y)
    for y in domain:
        distribution = Counter(tables[-1][y, *z][0] for z in product(domain, repeat=k))
        orbit = {y*u % m for u in units}
        assert set(distribution) == orbit
        assert set(distribution.values()) == {m**k // len(orbit)}
    print(f"p = {p}, digits = {digits}, seeds = {k}, {group}   {len(tables[-1])} complete inputs passed.")


def obstruction_test():
    patterns = 0
    odd = (1, 3, 5, 7)
    for signs in product((1, 3), repeat=4):
        h = dict(zip(odd, signs))
        if signs.count(1) != 2 or any(h[z] != h[(5*z) % 8] for z in odd):
            continue
        patterns += 1
        for z in odd:
            # Homogeneity determines the output at (-2,z) from (2,-z).
            outputs = {(a*2*h[(a*w) % 8]) % 8 for a in (1, -1) for w in (z, z+4)}
            assert len(outputs) == 1
            for residue in range(4):
                for seeds in product((residue, residue+4), repeat=4):
                    assert len(set(zip([next(iter(outputs))]*4, seeds))) < 4
    assert patterns == 2
    print("Modulus 8   Both balanced odd-seed patterns force a collision for every seed output.")


if __name__ == "__main__":
    exchange_test()
    group_test()
    pooling_test()
    shift_test()
    obstruction_test()
    for params in [(2, 4, 2), (2, 4, 2, "sign"), (2, 5, 1, "deep"),
                   (3, 3, 1), (3, 3, 2), (3, 3, 1, "deep"),
                   (5, 2, 1), (5, 2, 2)]:
        lift_test(*params)
