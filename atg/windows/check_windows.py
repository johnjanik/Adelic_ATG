"""Finite checks for Note 32. Uses the Python standard library."""

from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import cos, gcd, pi, radians, sin, sqrt

from windows import ball, phase, sign, sphere

TOL = 2e-10


def subgroups(m):
    """Build all subgroups of the two-dimensional quotient, one generator at a time."""
    universe = list(product(range(m), repeat=2))
    seed = frozenset([(0, 0)])
    seen, stack = {seed}, [seed]
    while stack:
        group = stack.pop()
        for x, y in universe:
            if (x, y) in group:
                continue
            new = frozenset(((u+k*x) % m, (v+k*y) % m)
                            for k in range(m) for u, v in group)
            if new not in seen:
                seen.add(new)
                stack.append(new)
    return seen


def check_quotients():
    count = 0
    for m in range(1, 13):
        groups = subgroups(m)
        for a in range(1, m+1):
            if m % a or gcd(a, m//a) != 1:
                continue
            b = m//a
            q, size, order, index = ball(7*a, 7*b, 2)
            assert q == F(a, b) and size == m
            candidates = [g for g in groups if len(g) == order]
            expected = frozenset(product(range(0, m, a), repeat=2))
            assert candidates == [expected]
            dual = set(product(range(0, m, b), repeat=2))
            assert len(dual) == index
            for r, s in product(range(m), repeat=2):
                z = sum(exp(2j*pi*((r*x+s*y) % m)/m) for x, y in expected)
                assert abs(z-(order if (r, s) in dual else 0)) < TOL
            count += 1
    print(f"{count} coprime splittings verified by subgroup enumeration and character sums.")


def check_contents():
    for s in (2, 3):
        for b in range(1, 19):
            primitive = sum(gcd(b, *x) == 1 for x in product(range(b), repeat=s))
            primes = [p for p in range(2, b+1)
                      if b % p == 0 and all(p % k for k in range(2, p))]
            count = b**s
            for p in primes:
                count = count//p**s*(p**s-1)
            assert primitive == count
    # Even if deterministic merging is allowed, distinct finite weights force identity.
    weights = [F(1, a*a) for a in (1, 3, 5, 7, 9)]
    matches = []
    for assignment in product(range(5), repeat=5):
        totals = [F(0)]*5
        for w, target in zip(weights, assignment):
            totals[target] += w
        if totals == weights:
            matches.append(assignment)
    assert matches == [tuple(range(5))]
    print("Primitive residue counts through 18 and all 3125 assignments of five weights passed.")


def check_packets():
    # Finite analogue on (Z/225)^2 with self-annihilating subgroup (15Z/225)^2.
    # Use a separable two-dimensional DFT to keep the calculation small.
    length = 15
    n = length**2
    roots = [exp(-2j*pi*t/n)/length for t in range(n)]

    def fourier(v):
        return [sum(z*roots[(i*j) % n] for i, z in enumerate(v)) for j in range(n)]

    def inner(x, y):
        return sum(a.conjugate()*b for a, b in zip(x, y))

    packets = []
    for p in (3, 5):
        t = length//p
        u = [float(i % length == t)/sqrt(length) for i in range(n)]
        v = [exp(2j*pi*t*i/n)/sqrt(length) if i % length == 0 else 0j for i in range(n)]
        initial = u, v
        for _ in range(4):
            for leg in (u, v):
                assert all(i % t == 0 for i, z in enumerate(leg) if abs(z) > TOL)
            assert abs(sum(abs(x)**2 for x in u[::length]) *
                       sum(abs(y)**2 for y in v[::length])) < TOL
            packets.append((u, v))
            u, v = fourier(u), fourier(v)
        assert abs(inner(initial[0], u)*inner(initial[1], v)-1) < TOL
    cycle = [1, 2, 3, 0, 5, 6, 7, 4]
    for i, (u, v) in enumerate(packets):
        for j, (a, b) in enumerate(packets):
            assert abs(inner(u, a)*inner(v, b)-int(i == j)) < TOL
            # Matrix elements of projection to the order-three window.
            value = inner(u[::5], a[::5])*inner(v[::5], b[::5])
            assert abs(value-int(i == j and i < 4)) < TOL
    for degrees in range(0, 91, 5):
        r = radians(degrees)
        rotation = [[(cos(r) if i == j else
                      sin(r) if i-j == 4 else -sin(r) if j-i == 4 else 0)
                     for j in range(8)] for i in range(8)]
        for i, j in product(range(8), repeat=2):
            assert rotation[cycle[i]][cycle[j]] == rotation[i][j]
        for theta in range(0, 361, 5):
            v = [0j]*8
            v[0], v[4] = 1/sqrt(2), exp(1j*radians(theta))/sqrt(2)
            out = [sum(a*b for a, b in zip(row, v)) for row in rotation]
            x, y = abs(out[0])**2, abs(out[4])**2
            p, q, c = phase(degrees, theta)
            assert max(abs(x-p), abs(y-q), abs(x*x/8+y*y/24-c)) < TOL
    print("Eight Fourier packets, the reciprocal window and 1387 phase/rotation pairs passed.")


def check_sign():
    # Compute conditional averages directly with a balanced last unresolved digit.
    # Integrate the unit-data branch over all seeds at precision 3^8.
    depth = 8
    size = 3**depth
    def angular(z):
        if not z:
            return -0.5
        while z % 3 == 0:
            z //= 3
        return exp(2j*pi*(z % 3)/3)

    values = [angular(z) for z in range(size)]
    previous = ratio = 0
    for j in range(1, depth+1):
        n = 3**j
        means = [sum(values[i::n])/(size//n) for i in range(n)]
        total = 1/3+(2/3)*sum(abs(x)**2 for x in means)/n
        volume, mass, contribution = sphere(j)
        assert volume == n*n-(n//3)**2
        assert abs(total-previous-float(mass)) < TOL
        ratio += 8*(total-previous)**2/volume
        assert abs(ratio-float(sign(j)[0])) < TOL
        assert contribution == 8*mass**2/volume
        previous = total
    for j in (1, 2, 4, 8, 32, 64):
        head, tail, gain = sign(j)
        assert head+tail == F(167, 240) and gain == F(240, 167)
    print("Ternary conditional masses through eight digits and exact concentration tail passed.")


if __name__ == "__main__":
    check_quotients()
    check_contents()
    check_packets()
    check_sign()
