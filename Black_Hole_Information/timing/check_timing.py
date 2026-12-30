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
    # A Gaussian dyadic readout needs no spare.
    U4 = np.eye(4, dtype=complex)
    U4[1:3, 1:3] = (1+1j)*G/2
    check("complex dyadic detector unitary", adj(U4) @ U4, I4)
    check("complex dyadic sector readout", conj(adj(U4), flag), minus)
    for state in (minus, plus, I4/4, kron(sample(0.6), sample(0.3, 0.7))):
        check("detector with mixed spare",
              np.trace(conj(U, kron(state, sample(0.4))) @ kron(flag, I)),
              np.trace(state @ minus))


def moments(n, a, d, z2):
    mu = (n-1)*z2
    M = ((n-1)/n)*(a*d+(n-2)*(a+d)*z2+(n-2)*(n-3)*z2*z2)
    return mu, M


def collective_tests():
    rows = []
    for n in range(2, 9):
        rho = sample(1/sqrt(n), 0.38)
        a, d = np.diag(rho).real
        z2 = abs(rho[0, 1])**2
        raw = kron(*([rho]*n))
        indices = np.arange(2**n)
        weight = np.array([j.bit_count() for j in range(2**n)])
        stat = raw*(weight[:, None] == weight[None, :])
        total = sum(kron(*([I]*j+[V]+[I]*(n-j-1))) for j in range(n))
        W = (total @ adj(total)-np.diag(weight))/n
        W2 = W @ W
        distance = weight[indices[:, None] ^ indices[None, :]]
        check("collective stationarity", W*(weight[:, None]-weight[None, :]), 0)
        mu, M = moments(n, a, d, z2)
        check("raw pair moments", [np.trace(stat @ W), np.trace(stat @ W2)], [mu, M])
        for ell in (0.0, 0.4, 1.0):
            out = stat*ell**distance
            mu2, M2 = moments(n, a, d, ell**2*z2)
            check("compared pair moments", [np.trace(out @ W), np.trace(out @ W2)], [mu2, M2])
            actual = td(stat, out)
            bound = (mu-mu2)**2/(2*(M+M2))
            assert bound <= actual+1e-12 and M2 <= M
            rows.append([n, ell, ell**2, mu, M, mu2, M2, bound, actual])
    table("collective.csv", "n ell m mean M mean_out M_out finite_bound TD", rows)


def named_tests():
    rows = []
    p = base[0, 0]
    for n in range(3, 9):
        s = 1/sqrt(n)
        rho = sample(s, 0.38)
        a, z2 = rho[0, 0].real, abs(rho[0, 1])**2
        raw = kron(*([rho]*n))
        bits = np.arange(2**n)
        masks = 1 << np.arange(n-1, -1, -1)
        ones = ((bits[:, None] & masks) != 0).astype(int)
        weight = ones.sum(axis=1)
        stat = raw*(weight[:, None] == weight[None, :])
        single = kron(V, np.eye(2**(n-1)))
        other = sum(kron(*([I]*j+[V]+[I]*(n-j-1))) for j in range(1, n))
        Y0 = (single @ adj(other)+other @ adj(single))/sqrt(n-1)
        check("named odd symmetry", conj(np.diag(1-2*ones[:, 0]), Y0), -Y0)

        for kind, flag in (("first", ones[:, 0]),
                           ("conditional", ones[:, 0]*ones[:, -1]),
                           ("phase", ones @ (np.arange(n)*0.72))):
            if kind == "phase":
                f = np.exp(1j*flag)
                channel = np.outer(f, f.conj())
            else:
                channel = (flag[:, None] == flag[None, :]).astype(float)
            out = stat*channel

            def deficits(prob):
                loss_matrix = np.zeros((n, n))
                law = prob**(n-weight)*(1-prob)**weight
                for i in range(n):
                    for j in range(i):
                        lower = bits[(ones[:, i]+ones[:, j]) == 0]
                        diff = 1-channel[lower+masks[i], lower+masks[j]].real
                        value = np.dot(law[lower], diff)/prob**2
                        loss_matrix[i, j] = loss_matrix[j, i] = value
                return loss_matrix

            loss0, losss = deficits(p), deficits(a)
            means = loss0.sum(axis=1)/(n-1)
            triangle = (2*(n-1)/(n-2)*(means[:, None]+means[None, :])
                        + 2*sqrt(p*(1-p)/(n-2)))
            assert np.all(p*loss0 <= triangle+1e-12)
            for i, j, k in product(range(n), repeat=3):
                if len({i, j, k}) < 3:
                    continue
                lower = bits[(ones[:, i]+ones[:, j]+ones[:, k]) == 0]
                x, y, z = (lower+masks[h] for h in (i, j, k))
                lhs = 1-channel[x, y].real
                rhs = 2*(2-channel[x, z].real-channel[z, y].real)
                assert np.all(lhs <= rhs+1e-12)
            measured = np.trace((stat-out) @ Y0)
            check("named loss with spectators", measured,
                  2*z2*losss[0].sum()/sqrt(n-1))
            delta = td(stat, out)
            if kind == "first":
                check("named pair dephased", means[0], 1)
                assert delta <= abs(rho[0, 1])+1e-12
            rows.append([n, kind, means[0], loss0.max(), measured.real/s, delta, delta/s])
    table("named.csv", "n channel mean_first max_pair scaled_moment TD scaled_TD", rows)


def scaling():
    rows = []
    u, v = np.diag(base)
    for j in range(2, 25, 2):
        n = 2**j
        rho = sample(1/sqrt(n))
        a, d = np.diag(rho).real
        z2 = abs(rho[0, 1])**2
        prob = (a*v+d*u)**2
        t, c = a*d*u*v/prob, z2*u*v/prob
        mu, M = moments(n, a, d, z2)
        entropy = n/4*prob*loss(t, c)
        rows.append([n, prob, c, entropy, sqrt(entropy/2), mu**2/(4*M)])
    beta = (v-u)**2
    limit = beta**2/(4*(u*v+beta+beta**2))
    check("disjoint entropy times n", n*entropy, beta**2/4, 2e-10)
    check("collective coefficient", mu**2/(4*M), limit, 7e-10)
    table("scaling.csv", "n mass c disjoint_entropy TD_upper collective_lower", rows)


def field_check():
    # Label L, label R, first probe, second probe. The clock precedes all four.
    turn = expm(-0.73j*Y)
    control = kron(kron(P, I)+kron(Q, X), I4)
    label = kron((I+0.3*X+0.2*Y)/2, I/2)
    source = kron(label, P, P)
    work = sample(0.6, 0.3)
    clock = compress(kron(work, work, base, base), [3, 5, 9, 12])
    clock /= np.trace(clock)
    diag = np.diag(np.diag(clock))
    endpoints = (diag[0, 0]+diag[3, 3]).real
    assert td(clock, diag) > 1e-3
    observations = [kron(np.diag(row), I4, Q, Q) for row in I4]
    for chi, b in product((-1, 1), repeat=2):
        standby = (I4+chi*kron(X, I))/2
        W1 = kron(standby, I4)+kron(I4-standby, kron(turn, I))
        W2 = kron(standby, I4)+kron(I4-standby, kron(I, turn))
        exchange = kron(S+(b-1)*F, I4)
        gates = [W1 @ control, exchange, adj(control) @ adj(exchange) @ W2]
        forward = sum(sqrt(j*(4-j))*kron(np.outer(I4[j], I4[j-1]), g)
                      for j, g in enumerate(gates, 1))
        for t in (0.17, 0.83, np.pi/2, 2.23):
            U = expm(-1j*t*(forward+adj(forward)))
            full = conj(U, kron(clock, source))
            reduced = conj(U, kron(diag, source))
            for obs in observations:
                check("field product at fixed position", np.trace((full-reduced) @ obs), 0)
            value = np.trace(full @ sum(observations))
            expected = endpoints*np.sin(t)**6*np.sin(0.73)**4*(1+b*0.3)/4
            check("field endpoint transfer", value, expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="also regenerate collective.pdf")
    options = parser.parse_args()
    preparation_data()
    pulse_tests()
    code_tests()
    detector()
    collective_tests()
    named_tests()
    scaling()
    field_check()
    if options.plot:
        from figures import draw
        draw()
    print("Maximum absolute discrepancies")
    for key, error in results.items():
        print(f"{key:38} {error:.3e}")
    print("All checks passed.")
