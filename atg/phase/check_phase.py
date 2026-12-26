"""Reproducible finite checks for Note 33. Run with Python 3.10+."""
from cmath import exp, pi
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isclose, isqrt

import phase as f


def rank(rows):
    """Rank by exact elimination, using the first pivot encountered."""
    pivots = {}
    for raw in rows:
        row = list(map(Fraction, raw))
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                pivots[j] = [x / row[j] for x in row]
                break
            row = [x-row[j]*y for x, y in zip(row, pivots[j])]
    return len(pivots)


def projections(b, k, scale, rows):
    """Independent construction using the two subgroup averages in (4)."""
    n = len(rows)

    def odd_row(i, ell):
        m = 2**(k+ell)
        nums = defaultdict(int)
        for j, sign in [(i, 1), (-i, -1)]:
            for period, v in [(m, 1), (m//2, -1)]:
                for t in range(j % period, n, period):
                    nums[t] += sign*v*(scale//2)//(n//period)
        return nums

    d = (b-1)//2
    expected = [{i: scale} for i in range(n)]
    for sphere, ell in [(1, b), (b, 1)]:
        step = 2**(k-sphere)
        for i in range(step, n, 2*step):
            for j, u in odd_row(i, ell).items():
                expected[i][j] = expected[i].get(j, 0) - u
            if sphere == b:
                for j, u in odd_row((i*2**(b-1)) % n, b).items():
                    assert u % 2**d == 0
                    expected[i][j] = expected[j][i] = u//2**d
    assert expected == rows


def fourier(rows):
    """W F is symmetric iff W commutes with F. Check in Z[x]/(x^(N/2)+1)."""
    n = len(rows)

    def entry(i, j):
        poly = [0]*(n//2)
        for t, v in rows[i].items():
            power = t*j % n
            poly[power % (n//2)] += v if power < n//2 else -v
        return poly

    for i, j in combinations(range(n), 2):
        assert entry(i, j) == entry(j, i)


def grid(b, k):
    scale, rows = f.matrix(b, k)
    n = len(rows)
    assert n == 4**k and scale == 2**(k+1)
    projections(b, k, scale, rows)
    assert gcd(*(v for r in rows for v in r.values())) == 1
    assert max(abs(v) for r in rows for v in r.values()) == scale
    assert all(rows[i] == {i: scale} for i in range(0, n, 2**k))
    classes = [k-((i & -i).bit_length()-1) if i else -k for i in range(n)]
    edges = set()
    for i, r in enumerate(rows):
        square = defaultdict(int)
        for j, a in r.items():
            assert rows[j][i] == a
            for t, u in rows[j].items():
                square[t] += a*u
        assert {t: v for t, v in square.items() if v} == {i: scale**2}
        edges.update(combinations(sorted({classes[j] for j in r}), 2))
    assert len(set(classes)) == 2*k+1 and edges == {(1, b)}
    if k <= 4:
        fourier(rows)
    even, odd = (f.local_inputs(b, k, s) for s in [1, -1])
    assert list(map(abs, even)) == list(map(abs, odd))
    if (b, k) == (3, 3):
        ix = (4, 36, 60, 28)
        assert [even[i] for i in ix] == [1, -1, 1, -1]
        assert [odd[i] for i in ix] == [1, -1, -1, 1]
    assert f.apply_scaled(rows, even) == [scale*x for x in even]
    moved = f.apply_scaled(rows, odd)
    assert moved == [scale*odd[i*2**(b-1) % n]//2**((b-1)//2) for i in range(n)]
    answers = [f.ball_probability(k, f.apply_scaled(rows, x)) for x in [even, odd]]
    assert answers == [1, 0]
    assert rank([[p, 1-p] for p in answers]) == 2
    assert rank([[f.ball_probability(k, x), 0] for x in [even, odd]]) == 1
    extrema = []
    for group in [0, 1]:
        z = [1]*n
        for pair in f.pairs(b, k):
            for i, sign in pair[group].items():
                z[i] = sign
        extrema.append(f.ball_probability(k, f.apply_scaled(rows, z)))
    assert tuple(extrema) == f.readout(b, k, k)[0]
    for angle in (0, 22, 90, 180, 314):
        y = f.apply_scaled(rows, f.local_inputs(b, k, exp(1j*pi*angle/180)))
        mass = sum(abs(v)**2 for v in y[::2**(k-1)]) / sum(abs(v)**2 for v in y)
        p, c = f.packet(b, angle)
        assert isclose(mass, p, abs_tol=1e-12)
        assert isclose(c, mass**2 / 3 + (1-mass)**2 / (3*4**(b-1)), abs_tol=1e-12)


def refine(b, k):
    """Each coarse cell splits into two even-indexed cells at the next level."""
    a, small = f.matrix(b, k)
    c, big = f.matrix(b, k+1)
    for i, r in enumerate(big):
        row = defaultdict(int)
        for j, u in r.items():
            if j % 2 == 0:
                row[(j//2) % len(small)] += a*u
        ref = {} if i % 2 else small[(i//2) % len(small)]
        assert {t: v for t, v in row.items() if v} == {t: c*v for t, v in ref.items()}


def walsh_basis():
    scale, rows = f.matrix(3, 3)
    n = len(rows)
    columns, swaps = [], {}
    remaining = set(range(n))
    for pair in f.pairs(3, 3):
        first = []
        for block in pair:
            assert remaining.issuperset(block)
            remaining.difference_update(block)
            first.append(len(columns))
            m = len(block)
            assert isqrt(m)**2 == m
            for j in range(m):
                x = [0]*n
                for t, (i, sign) in enumerate(block.items()):
                    x[i] = sign * (-1)**((j & t).bit_count()) * (scale//isqrt(m))
                columns.append(x)
        i, j = first
        swaps[i], swaps[j] = j, i
    columns += [[scale*(t == i) for t in range(n)] for i in remaining]
    assert len(columns) == n and len(swaps) == 4
    for i, x in enumerate(columns):
        for j, y in enumerate(columns):
            assert sum(u*v for u, v in zip(x, y)) == scale**2*(i == j)
        assert f.apply_scaled(rows, x) == [scale*v for v in columns[swaps.get(i, i)]]


def reconstruct():
    """Test the complex mixed differences on an independent Fourier example."""
    n = 8
    V = [[exp(2j*pi*i*j/n)/n**0.5 for j in range(n)] for i in (1, 2, 4)]

    def p(changes):
        z = [changes.get(i, 1) for i in range(n)]
        return sum(abs(sum(x*y for x, y in zip(r, z)))**2 for r in V) / n

    def mixed(i, j, v):
        return p({i: -1, j: v}) - p({i: -1}) - p({j: v}) + p({})

    for i, j in combinations(range(n), 2):
        real = n*mixed(i, j, -1)/8
        imag = n*mixed(i, j, 1j)/4 - real
        actual = sum(r[i].conjugate()*r[j] for r in V)
        assert abs(real + 1j*imag - actual) < 1e-12


def kronecker(a, b):
    return [[x*y for x in r for y in s] for r in a for s in b]


def measurement_choices():
    # A second example, with one mixed pair and an isolated position.
    V = [[3, 4, 0], [-4, 3, 0], [0, 0, 5]]
    D = [[int(i == j == k) for j, k in product(range(3), repeat=2)] for i in range(3)]
    O = [[x*y for x in r for y in r] for r in V]
    Y = [[sum(x*y for x, y in zip(r, z))**2 for r in V]
         for z in product([-1, 1], repeat=3)]
    assert rank(Y) == 2
    assert rank(D+O) == 4
    assert rank(kronecker(D+O, D+O)) == 16
    assert rank(kronecker(D, D)+kronecker(O, O)) == 3**2 + 3**2 - 2**2
    assert f.ranks(3, 3, 1)[:3] == (64, 65, 65)
    assert f.ranks(3, 3, 8)[:3] == (64**8, 65**8, 64**8 + 7**8 - 6**8)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the assertions.")
    for b, k in [(3, 3), (3, 4), (3, 5), (5, 5)]:
        grid(b, k)
        print(f"Passed projection, involution, price, graph and probability checks at b={b}, k={k}")
    refine(3, 3)
    refine(3, 4)
    walsh_basis()
    assert f.packet(3, 0)[1] / f.packet(3, 180)[1] == 16
    assert f.readout(3, 10, 6)[1] == (0, 0)
    assert f.readout(3, 10, 8)[1] == (0, Fraction(1, 256))
    reconstruct()
    measurement_choices()
    print("Passed exact Fourier commutation at k=3,4, refinement, Walsh basis,")
    print("readout, phase reconstruction and measurement rank checks.")
