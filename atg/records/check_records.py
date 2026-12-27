"""Finite tests for Note 47. These do not verify convergence or statistical impossibility."""
from fractions import Fraction as Q
from itertools import product
from math import comb, fsum, isclose, pi, sin, tan

from records import chains, confidence, hidden, moment, pointer, source_bounds


def check_phase():
    for m in [2, 4, 8, 16, 32, 64]:
        a = Q(1, m)
        for k in range(-m-2, m+3):
            overlap = Q(sum(0 <= j+k < m for j in range(m)), m)
            r = moment(m, k)
            assert r == a + (1-a)*overlap*overlap
            assert 0 < r <= 1 and m**3 % r.denominator == 0
        for n in (1, 2, 7, m, m+1, m+3):
            direct = sum(moment(m, i-j) for i in range(n) for j in range(n))/(n*n)
            got = hidden(m, n, .1)
            assert got["return"] == direct
            assert a <= direct <= 1
            if n <= m+1:
                assert 1-direct == (1-a)*(Q(2*(n*n-1), 3*n*m)-Q(n*n-1, 6*m*m))
    sample = hidden(1024, 8, .1)
    assert sample["return"] == Q(2136505835, 2147483648)
    assert sample["arc_lower"] > .9493
    assert isclose(sample["arc_mass"], .986611638804, abs_tol=1.e-12)

    # Independent integration. Multiply the autocorrelation by 2-2 cos(x)
    # to take the second difference of its triangular-squared coefficients.
    for m, radius in [(2, .1), (4, .5), (16, 2.), (128, .7), (1024, .1)]:
        def density(x):
            if x == 0:
                return (2*m*m+1)/(3*m)
            return (4/m-2*sin(m*x)/(m*m*tan(x/2)))/(4*sin(x/2)**2)
        count = 8192
        step = radius/count
        integral = density(0)+density(radius)
        integral += fsum((4 if j % 2 else 2)*density(j*step) for j in range(1, count))
        arc = integral*step/3*(1-1/m)/pi
        got = hidden(m, 8, radius)
        assert isclose(got["arc_mass"], arc, rel_tol=2.e-10)
        assert got["arc_lower"] <= arc <= 1-1/m
    print("Dyadic coefficients, return probabilities and independent arc integrals passed.")


def check_chains():
    b = Q(1, 8)
    for p, expected in [(2, "0.974713"), (3, "0.999123"), (5, "0.999997")]:
        lo, hi = source_bounds(p)
        inner_lo, inner_hi = source_bounds(p, 96)
        assert lo < inner_lo < inner_hi < hi
        assert f"{float(1-(1-b)*lo**2):.6f}" == expected
        assert f"{float(1-(1-b)*hi**2):.6f}" == expected
        got = chains(p, b, 8)
        assert got["on_chain"] == Q(15, 64)
        assert got["trace_interval_width"] < 1.e-27
        # Integrate (6) over the chain distribution (7) to the 64-term cutoff.
        d, k = [Q(1)], p
        while k <= 64:
            d.append(source_bounds(k)[0]**2)
            k *= p
        d += [Q(0), Q(0)]
        weights = [n*(d[n-1]-2*d[n]+d[n+1]) for n in range(1, len(d)-1)]
        assert min(weights) >= 0 and sum(weights) == 1
        mean = sum(w*chains(p, b, n)["on_chain"] for n, w in enumerate(weights, 1))
        assert mean == 1-(1-b)*lo**2
        assert float(mean) == got["trace_mean"]
    # On every n-chain, M-u_n 11* = (1-b)(I-11*/n).
    for n in range(1, 7):
        for weight in (Q(0), b, Q(1)):
            u = chains(3, weight, n)["on_chain"]
            assert u*n == 1+(n-1)*weight
            for w in product((-1, 0, 1), repeat=n):
                mean = Q(sum(w), n)
                form = (1-weight)*sum(x*x for x in w)+(weight-u)*sum(w)**2
                assert form == (1-weight)*sum((x-mean)**2 for x in w) >= 0
    print("Chain weights, trace means and sharp quadratic forms passed.")


def check_shift():
    for n in [1, 2, 3, 8, 32]:
        for e in [(1, -1), (1,), (0,), (1, 2, -3), (1, 0, -1), (1, -2, 1), (2, 3)]:
            data = pointer(n, .1, shift=e)
            norm = 2+sum(x*x for x in e)
            shifted = [0]*(len(e)+n-1)
            for j in range(n):
                for i, x in enumerate(e):
                    shifted[j+i] += x
            assert data["identity"] == Q(2, norm)
            assert data["return"] == Q(2*n*n+sum(x*x for x in shifted), n*n*norm)
            assert 0 <= data["arc_mass"] <= data["support_bound"]+1e-14
            assert ("arc_bound" in data) == (sum(e) == 0)
            if sum(e) == 0:
                y = [0]+[sum(e[:j]) for j in range(1, len(e)+1)]
                assert y[0] == y[-1] == 0
                assert tuple(v-u for u, v in zip(y, y[1:])) == e
                assert data["witness_norm_squared"] == Q(sum(x*x for x in y), norm)
                assert data["arc_mass"] <= data["arc_bound"]+1e-14
                assert 0 <= data["return"]-data["identity"] <= data["return_excess_bound"]
        for delta in (1e-8, .1, 1., 3.):
            data = pointer(n, delta)
            assert data["first_moment"] == Q(1, 4)
            assert data["return"] == Q(1, 2)+Q(1, 2*n*n)
            assert data["arc_mass"] > 0
            assert isclose(data["arc_mass"], (delta-sin(delta))/(2*pi), abs_tol=1.e-16)
            assert isclose(data["arc_bound"], sin(delta/2)**2)
        # Cyclic and bilateral shift overlaps agree through order n.
        L = n+2
        e = [1, -1]+[0]*(L-2)
        def cyclic(k):
            return Q(2+sum(x*e[(j+k) % L] for j, x in enumerate(e)), 4)
        for k in range(-n, n+1):
            assert cyclic(k) == (1 if not k else Q(1, 4) if abs(k) == 1 else Q(1, 2))
        assert cyclic(L) == 1
    print("Shift overlaps, finite difference witnesses and cyclic realizations passed.")


def check_flags():
    for n in [1, 8, 64]:
        for b in (Q(0), Q(1, 8), Q(1, 2), Q(3, 4), Q(1)):
            errors = sum(comb(n, j)*b**j*(1-b)**(n-j) for j in range(n+1)
                         if confidence(n, j, .05)["identity_lower"] > b)
            assert errors <= Q(1, 20)
    for fn, args in [(hidden, (12, 8, .1)), (pointer, (0, .1)), (pointer, (8, pi)),
                     (pointer, (1, .2, (), ())), (chains, (9, 0, 1)),
                     (confidence, (10, 11, .05))]:
        try:
            fn(*args)
        except ValueError:
            continue
        raise AssertionError(args)
    print("Fixed-sample flag coverage examples and invalid inputs passed.")


if __name__ == "__main__":
    check_phase()
    check_chains()
    check_shift()
    check_flags()
