"""Exact ATG cuts and directed bounds on two optional families of marks."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import sympy as sp

from incidence import accepts, pairs, partitions, save
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "direction"))
from arithmetic import coupling, joint, measure, minus, times, over, V, Z  # noqa: E402


def rank_tests():
    # One input-output position at each of six sites, plus the flag site.
    # Flatten five sites against site six and the flag.
    rows = []
    for n in range(1, 4):
        ms = list(partitions(frozenset(range(2*n))))
        accepted, full = [], []
        for w in product((0, 1), repeat=2*n-1):
            row, row_ext = [], []
            for bit in (0, 1):
                s = frozenset(i for i, b in enumerate(w+(bit,)) if b)
                flags = [int(accepts(s, m)) for m in ms]
                row.extend(flags)
                # The nonzero common rejection vector contributes one column per bit.
                row_ext.extend(flags+[int(len(s) != n)])
            accepted.append(row)
            full.append(row_ext)
        a, b = sp.Matrix(accepted), sp.Matrix(full)
        rows.append((2*n, a.rank(), b.rank()))
        if n == 3:
            assert (a.rank(), b.rank()) == (20, 21)
    A = sp.Matrix([[int(accepts(frozenset(i for i, b in enumerate(w) if b), m))
                    for m in pairs] for w in product((0, 1), repeat=6) if sum(w) == 3])
    assert A.rank() == 10 and all(sum(row) == 6 for row in A.tolist())
    T = sp.Matrix(8, 8, lambda a, b: int(a+b == 7))
    assert T.rank() == 8
    print("Exact flattening ranks (records, accepted, with rejection)", rows)
    print("Rank at the matching flag", A.rank())


def edge_mass(t):
    # Haar mass of the forward domain minus its intersection with the range.
    def volume(back):
        a = F(1), F(1)
        for j, d in enumerate(joint(t)):
            a = times(a, measure(j != 1, [d, 1/d] if back else [d]))
        return a
    return over(minus(volume(False), volume(True)), times(times(Z, Z), V))


def interval(a):
    # Enclose a positive rational interval with seven significant decimal places.
    lo, hi = a
    assert 0 < lo <= hi
    places = 6
    while lo*10**places < 10**6:
        places += 1
    units = 10**places
    def decimal(n):
        return f"{n//units}.{n%units:0{places}d}"
    return decimal(int(lo*units//1)), decimal(int(-((-hi*units)//1)))


def marks():
    rows = []
    for family in ([F(2), F(3), F(5)], [F(2), F(3, 2), F(5, 4)]):
        levels = {}
        for bits in product((0, 1), repeat=6):
            value = F(1)
            for a, q in enumerate(family):
                value *= q**sum(bits[2*a:2*a+2])
            levels[value] = levels.get(value, 0)+1
        assert len(levels) == 27 and sorted(levels.values()) == [1]*8+[2]*12+[4]*6+[8]
        ranges = []
        for q in family:
            mass = edge_mass(q)
            lo, hi = coupling(q)
            rate = tuple(y*y*(q-1)**2/q for y in (lo, hi))
            ranges.append(rate)
            rows.append((str(q), *interval(mass), *interval(rate)))
        assert all(a[1] < b[0] for a, b in zip(sorted(ranges), sorted(ranges)[1:]))
    save("marks", "ratio lower_mass_lo lower_mass_hi rate_lo rate_hi", [rows[i] for i in (0,1,2,4,5)])
    print("Two multiplicatively independent triples, both with distinct leading rates.")


if __name__ == "__main__":
    rank_tests()
    marks()
