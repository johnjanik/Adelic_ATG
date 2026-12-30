"""Checks for timing-sector distinguishability. Run with assertions enabled.

All probability masses are for complete triples before any postselection.
Small complex shell integrals use exact rational endpoints and double precision.
"""
import argparse
import csv
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from math import exp, gcd, lcm, log, sqrt

import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise SystemExit("Run without -O to retain the assertions.")

results = {}


def check(label, value, target, tol=2e-11):
    error = float(np.max(np.abs(np.asarray(value)-target)))
    assert error < tol, (label, error, value, target)
    results[label] = max(results.get(label, 0), error)


def table(filename, columns, rows):
    with open(filename, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(columns.split())
        for row in rows:
            w.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x
                        for x in row])


@lru_cache(None)
def L(n):
    return lcm(*range(1, n+1))


@lru_cache(None)
def moment(cut, ratios, psi, k=0.0):
    """Integral of exp(i k log x) over simultaneous one-arm source domains.

    The reciprocal real variable w=1/x ranges over [1,cut+1).
    At a dilation d, the target depth is floor(w/d).
    """
    ratios = (Fr(1),) + tuple(ratios)
    low, high = max(ratios), Fr(cut+1)
    if low >= high:
        return 0j
    grid = sorted({low, high} | {
        d*j for d in ratios for j in range(1, int(high/d)+1)
        if low < d*j < high})
    total = 0j
    t = complex(0 if psi else -1, -k)
    for lo, hi in zip(grid, grid[1:]):
        idx = 1
        for d in ratios:
            a, b = d.numerator, d.denominator
            target = L(int(lo/d))
            idx = lcm(idx, b*(target//gcd(a, target)))
        width = log(float(hi/lo))
        val = width if t == 0 else np.exp(t*log(float(lo)))*np.expm1(t*width)/t
        total += val/idx
    return total


def edge(q, cut):
    """First edge of a q-chain. Subtract the intersection with predecessor cells."""
    k = log(float(q))

    def raw(d, back, psi, angle):
        return moment(cut, (d, 1/d) if back else (d,), psi, angle)/moment(cut, (), psi)

    def triple(back, angle):
        return (raw(q, back, True, angle)*raw(q, back, False, -angle)
                * raw(1/q**2, back, True, 0))

    total = triple(False, 0).real
    p = total-triple(True, 0).real
    phi = (triple(False, k)-triple(True, k))/p
    price = (raw(q, False, False, 0)**2*raw(q**2, False, False, 0)).real
    return total, p, phi, price


def preparation_data():
    rows = []

    def record(label, q, p, char, lam):
        A = 4*q*q*p**4
        c = ((q-1)*lam*abs(char))**2/(4*q)
        b = (p*(q-1)*lam)**2
        rows.append([label, q, p, abs(char), lam, A, c, 4*c*c, b])

    for q in (Fr(3, 2), Fr(2), Fr(4, 3)):
        t, p, char, lam = edge(q, 64)
        check("arithmetic convergence", edge(q, 48), (t, p, char, lam), 3e-13)
        assert 0 < p <= t and 0 < abs(char) <= 1
        if q == Fr(3, 2):
            assert 0.00626382 < t < 0.00626383 and 0.0056134598 < lam < 0.0056134600
        record("first_"+str(q), float(q), p, char, lam)

    # Compare with the narrower ratio-two cell of the earlier routing study.
    V, Z = [moment(64, (), psi).real for psi in (False, True)]
    k, width = log(2), log(1.5)
    char = (np.expm1(1j*k*width)/(1j*k*width)
            * np.expm1((1-1j*k)*width)/(0.5*(1-1j*k)))
    mass = width/(2*Z)/(12*V)*sum(log(1+1/j)/L(j) for j in range(4, 9))/(4*Z)
    assert 0.00018430672121 < mass < 0.00018430672122
    record("routing_2", 2.0, mass, char, edge(Fr(2), 64)[3])
    table("arithmetic.csv", "edge q p abs_phi lambda activation c2 entropy4 collective_b", rows)
    return rows


I = np.eye(2)
P, Q = np.diag([1, 0]), np.diag([0, 1])
X = I[::-1]
Z = P-Q
V = np.array([[0, 0], [1, 0]])
Y = 1j*(V-V.T)
I4 = np.eye(4)
S = I4[[0, 2, 1, 3]]
F = S-np.diag([1, 0, 0, 1])
plus, minus = (I4+S)/6, (I4-S)/2  # normalized sector states
ratio = 1.5
base = (P+ratio*Q)/(1+ratio)


def kron(*ops):
    value = ops[0]
    for op in ops[1:]:
        value = np.kron(value, op)
    return value


def adj(A):
    return A.T.conj()


def conj(U, A):
    return U @ A @ adj(U)


def td(A, B):
    return float(abs(np.linalg.eigvalsh(A-B)).sum()/2)


def sample(s, phase=0.0):
    # Finite two-level calibration, with unit coupling and no rejected inputs.
    generator = np.exp(1j*phase)*V+np.exp(-1j*phase)*V.T
    return conj(expm(1j*s*generator), base)


def codes():
    # An integer in the high two bits specifies the working levels.
    for b1, b2 in product((1, 2), repeat=2):
        yield b1, b2, [3, 4+b1, 8+b2, 12]


def compress(A, indices):
    return A[np.ix_(indices, indices)]


def pulse_tests():
    # The conserved coordinate is a spectator in this finite test.
    # Its transition is a model of the reflected edge, not a real-shell integral.
    D = kron(I, Z)
    for s in (-0.53, 0, 0.2, 0.61):
        H = kron(X, I)
        density = conj(expm(1j*s*H), kron(base, base))
        check("pulse symmetry", conj(D, density), density)
        check("fixed joint shift", conj(D, kron(V, I)), kron(V, I))
        check("invisible reflected shift", conj(D, kron(I, V)), -kron(I, V))
        check("endpoint tensor compression", density, kron(sample(s), base))
    check("independent sign expectations",
          sum(conj(kron(U, W), F) for U, W in product((I, Z), repeat=2))/4, 0)
    for m in (0, 0.35, -0.53, 1, 1j, 0.22+0.68j, -1):
        d = np.diag(np.diag(plus-minus)).astype(complex)
        d[1, 2], d[2, 1] = 2*m/3, 2*np.conj(m)/3
        check("sector trace distance", td(d, 0), (1+max(1, 2*abs(m)))/3)


def loss(t, c):
    # Stable expansion for very small contrast.
    r = c/t
    if r < 1e-3:
        return t*r**2*(1+r*r/6+r**4/15+r**6/28)
    return float((t+c)*np.log1p(r)+(t-c)*np.log1p(-r))


def code_tests():
    rows = []
    six = [i for i in range(16) if i.bit_count() == 2]
    assert len(six) == 6
    # Operators fixed by all four balancing-position projections.
    eq = np.array([[int(i % 4 == j % 4) for j in six] for i in six])
    raw_units = np.eye(36).reshape(-1, 6, 6)*eq
    flip = compress(kron(I4, S), six)
    invariant = (raw_units+flip @ raw_units @ flip.T)/2
    assert np.linalg.matrix_rank(raw_units.reshape(36, 36)) == 10
    assert np.linalg.matrix_rank(invariant.reshape(36, 36)) == 6
    for s in (0, 0.001, 0.1, 0.32, 0.73):
        for phase in (0.47, -0.47):
            working = sample(s, phase)
            a, d = np.diag(working).real
            z = working[0, 1]
            u, v = np.diag(base)
            rho = kron(working, working, base, base)
            prob = (a*v+d*u)**2
            t = a*d*u*v/prob
            for b1, b2, words in codes():
                assert all(w.bit_count() == 2 for w in words)
                clock = compress(rho, words)
                check("activation", np.trace(clock), prob)
                clock /= prob
                c = abs(z)**2*u*v/prob if b1 == b2 else 0.0
                predicted = np.diag([(a*v)**2/prob, t, t, (d*u)**2/prob])+c*F
                check("four clock words", clock, predicted)
                check("antisymmetric probability", np.trace(clock @ minus), t-c)
                diag = np.diag(np.diag(clock))
                check("coherence trace distance", td(clock, diag), c)
                check("swap difference", np.trace((clock-diag) @ S), 2*c)
                def phi(x):
                    eig = np.linalg.eigvalsh(x)
                    return np.dot(eig, np.log(eig))
                check("entropy loss", phi(clock)-phi(diag), loss(t, c))
                test_swap = compress(kron(S, I4), words)
                check("working exchange", np.linalg.matrix_rank(test_swap), 4 if b1 == b2 else 2)
                mask = np.array([[int(i % 4 == j % 4) for j in words] for i in words])
                check("protected dimension", mask.sum(), 6 if b1 == b2 else 4)
                if phase > 0:
                    rows.append([s, f"{b1:02b}", f"{b2:02b}", prob, t, c, t-c,
                                 loss(t, c), mask.sum()])
    table("encodings.csv", "s buffer_01 buffer_10 mass middle_pop c p_minus entropy_loss dimension", rows)


def detector():
    # The middle exchange times an additional neutral bit has dimension four.
    # Entries of the two simultaneous Hadamard rotations are all dyadic.
    G = np.array([[1, 1], [1, -1]])
    U = np.eye(8)
    U[2:6, 2:6] = kron(G, G)/2
    check("dyadic detector unitary", U.T @ U, np.eye(8))
    assert np.array_equal(np.rint(2*U), 2*U)
    flag = np.diag([0, 0, 1, 0])
    check("sector to position", conj(U.T, kron(flag, I)), kron(minus, I))
    for state in (minus, plus, I4/4, kron(sample(0.6), sample(0.3, 0.7))):
        check("detector with mixed spare",
              np.trace(conj(U, kron(state, sample(0.4))) @ kron(flag, I)),
              np.trace(state @ minus))
