"""Finite two-record realizations of the symmetric pairing measurement."""
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
from incidence import save, valid, words

if not __debug__:
    raise SystemExit("Assertions are required.")


def trial(r, q):
    a, s = F(q*q-1, q*q+1), F(2*q, q*q+1)
    assert a*a+s*s == 1
    edges = list(combinations(range(2*r), 2))
    norm = sum(a**(2*i) for i in range(r*r))
    worst = 0
    for w in words(r):
        amps = []
        survivor = F(1)
        for e in edges:
            if valid(w, e):
                amps.append(survivor*s)
                survivor *= a
        assert survivor == a**(r*r)
        assert sum(x*x for x in amps) == 1-survivor**2
        err = sqrt(sum((float(x/s)/sqrt(float(norm))-1/r)**2 for x in amps))
        worst = max(worst, err)
    bound = float(a**(1-r*r)-1)
    assert worst <= bound+1.e-14
    return worst, bound, float(a**(2*r*r*q*q))


def filters():
    # With complementary inputs and weight-three support, test all
    # 2^18 remaining selectors for the necessary endpoint swaps.
    pts = words(3)
    a, b = pts[0], pts[-1]
    full = frozenset(range(6))
    pair_sites = [frozenset((i, i+3)) for i in range(3)]
    base = {a, b}
    forced = base | {w ^ e for e in pair_sites for w in base}
    assert len(forced) == 8
    good = 0
    for f in product((0, 1), repeat=len(pts)-2):
        h = base | {v for v, i in zip(pts[1:-1], f) if i}
        if not forced <= h:
            continue
        if all((w-e) | (a & e) in h and (a-e) | (w & e) in h for w in h for e in pair_sites):
            assert h == forced
            good += 1
    assert good == 1
    # Verify the converse on all two-copy inputs.
    all_bits = [frozenset(i for i in full if v[i]) for v in product((0, 1), repeat=6)]
    for v, w in product(all_bits, repeat=2):
        for e in pair_sites:
            swapped = ((w-e) | (v & e) in forced and (v-e) | (w & e) in forced)
            assert swapped == (v in forced and w in forced)
    print("One local selector among 262144 weight-three filters passing the endpoints.")


def main():
    filters()
    table = []
    for q in [8, 16, 32, 64, 128]:
        x, y, z = [sum(k) for k in zip(trial(3, q), trial(2, q))]
        table.append((q, q*q, f"{x:.11g}", f"{y:.11g}", f"{z:.11g}"))
    save("weak", "q cycles sum_of_stage_errors analytic_bound rejection_bound", table)
    print("Exact rational survival probabilities and finite monitoring bounds verified.")


if __name__ == "__main__":
    main()
