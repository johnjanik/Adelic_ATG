"""Reversible compensation on four arithmetic records. Run with assertions enabled."""
import argparse
import csv
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from math import log2, sqrt, log, lcm, gcd, pi

import numpy as np
from scipy.linalg import expm
from sympy import SparseMatrix

if not __debug__:
    raise SystemExit("Enable assertions by running without -O.")

errors = {}


def check(name, lhs, rhs, tol=3e-12):
    diff = float(np.max(np.abs(np.asarray(lhs)-rhs)))
    assert diff < tol, (name, diff)
    errors[name] = max(errors.get(name, 0.0), diff)


def save(file, header, rows):
    with open(file, "w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                             for v in row])


# The two bits of a word's index are its working positions.
def words(i, j):
    return ["0011", "01"+i, "10"+j, "1100"]


A, B = "01", "10"
common = words(A, A)
tagged = words(B, A)
shell = {f"{i:04b}" for i in range(16) if i.bit_count() == 2}


def unit(dst, src):
    return tuple(a+b for a, b in zip(dst, src))


def mirror_terms(code, extra=None):
    # Basis I, P, Q, V, V* on each triple. Independent I, D, S on the matter site.
    terms = {("I",)*5: 1}
    for j, w in enumerate(code):
        terms[unit(w, w)+("I",)] = -1
        terms[unit(code[3-j], w)+("D" if j in (0, 3) else "S",)] = 1
    if extra:
        assert extra in shell-set(code)
        terms[unit(extra, extra)+("I",)] = -2
    return terms


def cut(terms, left):
    rows, cols, entries = {}, {}, {}
    for labels, value in terms.items():
        lkey = tuple(x for j, x in enumerate(labels) if j in left)
        rkey = tuple(x for j, x in enumerate(labels) if j not in left)
        i, j = rows.setdefault(lkey, len(rows)), cols.setdefault(rkey, len(cols))
        entries[i, j] = value
    return int(SparseMatrix(len(rows), len(cols), entries).rank())


def three_neighbors(weights):
    """Find three terms forming the linear coefficient of one product curve."""
    for center in (f"{i:04b}" for i in range(16)):
        near = [w for w in weights if sum(x != y for x, y in zip(w, center)) == 1]
        if len(near) < 3:
            continue
        near = sorted(near)[:3]
        slopes = [0]*4
        for w in near:
            j = next(i for i in range(4) if center[i] != w[i])
            slopes[j] = weights[w]
        assert sum(bool(t) for t in slopes) == 3
        # Check the derivative on the entire dictionary of binary words.
        for bits in product("01", repeat=4):
            w = "".join(bits)
            changes = [i for i in range(4) if center[i] != w[i]]
            derivative = slopes[changes[0]] if len(changes) == 1 else 0
            assert derivative == (weights[w] if w in near else 0)
        return center
    return None


def controller_terms(leak):
    terms = {("I",)*4: 1}
    # The first two factors below stand for a single nonidentity product
    # projector, independent of the identity on both sites.
    control = ("P", "Q") if leak else ("active", "active")
    for src in (A, B):
        terms[control+unit(src, src)] = -1
        terms[control+unit(src[::-1], src)] = 1
    return terms


def price_tests():
    rows = []
    for i, j in product((A, B), repeat=2):
        code = words(i, j)
        for extra in [None]+sorted(shell-set(code)):
            t = mirror_terms(code, extra)
            weights = {w: 1 for w in code}
            if extra:
                weights[extra] = 2
            center = three_neighbors(weights)
            upper = 5+len(weights)-int(center is not None)
            ranks = [cut(t, set(s)) for s in combinations(range(4), 2)]
            best = max(cut(t, {k for k in range(4) if mask & (1 << k)})
                       for mask in range(1, 16))
            predicted = 8 if i == j and not extra else 9
            assert best == max(ranks) == upper == predicted
            rows.append([i, j, extra or "-", center or "-", *ranks, best, log2(best)])
    save("prices.csv", "B01 B10 sign center W1W2 W1B1 W1B2 W2B1 W2B2 B1B2 rate_base bits", rows)
    for leak in (True, False):
        t = controller_terms(leak)
        assert cut(t, {2}) == cut(t, {3}) == len(t) == 5
    return len(rows)


def kron(*ops):
    m = ops[0]
    for op in ops[1:]:
        m = np.kron(m, op)
    return m


def dag(x):
    return x.T.conj()


def move(u, rho):
    return u @ rho @ dag(u)


def td(x, y):
    return float(np.abs(np.linalg.eigvalsh(x-y)).sum()/2)


def projector(v):
    return np.outer(v, v.conj())


I, I3, I4 = (np.eye(j) for j in (2, 3, 4))
X = I[::-1]
P, Q = np.diag([1, 0]), np.diag([0, 1])
S = I4[[0, 2, 1, 3]]
turn = I3[[0, 2, 1]]  # vacuum fixed, two probe positions exchanged
probe = projector(I3[1])
read = projector(I3[2])
Id = np.eye(36)
ladder = np.diag([sqrt(3), 2, sqrt(3)], 1)
ladder = ladder + ladder.T


def gates(sign):
    c = kron(kron(P, I)+kron(Q, X), I3, I3)
    sx = kron(S, I3, I3)
    h = (I4+sign*kron(X, I))/2
    u = kron(h, I3, I3)+kron(I4-h, turn, I3)
    v = kron(h, I3, I3)+kron(I4-h, I3, turn)
    return [u @ c, sx, c.T @ sx.T @ v]


def clock_path(sign):
    gs = gates(sign)
    endpoint = gs[2] @ gs[1] @ gs[0]
    check("endpoint involution", endpoint @ endpoint, Id)
    assert np.array_equal(np.round(4*endpoint), 4*endpoint)
    assert np.any(np.round(4*endpoint).astype(int) % 2)
    # Exact certificate on dyadic matrices, using small integer coordinates.
    mat = np.stack([4*Id, 4*gs[1], 4*endpoint]).astype(int).reshape(3, -1)
    assert SparseMatrix((mat @ mat.T).tolist()).det() != 0
    h = sum(ladder[j+1, j]*kron(np.outer(I4[j+1], I4[j]), g)
            for j, g in enumerate(gs))
    h = h+h.T
    mirror = sum(kron(np.outer(I4[3-j], I4[j]), gate)
                 for j, gate in enumerate((endpoint, gs[1], gs[1], endpoint)))
    check("active mirror", expm(-1j*np.pi/2*(h+np.eye(144))), mirror)
    return h, mirror


def physical_tests():
    # Include all 3^4 clock words. After the exact factorization into matter
    # and clock transitions it suffices to store matter blocks only on the path.
    rows = []
    idx = lambda w: int(w, 3)
    U = expm(0.49j*X)
    r = move(U, (P+1.5*Q)/2.5)
    ell = (P+1.5*Q)/2.5
    extend = lambda x: np.diag([0, 0, .3])+.7*np.pad(x, ((0, 1), (0, 1)))
    raw = kron(extend(r), extend(r), extend(ell), extend(ell))
    energies = np.array([w.count("1") for w in product("012", repeat=4)])
    phase = np.eye(81)
    phase[idx("1010"), idx("1010")] = -1
    assert td(raw, move(phase, raw)) > 0
    for sign in (-1, 1):
        h, mirror = clock_path(sign)
        for x in (-.5, .25, .8):
            matter = kron((I+x*X)/2, I/2, probe, probe)
            for time in (0.0, .27, np.pi/4, 1.29, np.pi/2):
                evolution = expm(-1j*time*(h+np.eye(144)))
                k = expm(-1j*time*ladder)
                values = []
                for code in (common, tagged):
                    ids = [idx(w) for w in code]
                    assert len(set(ids)) == 4 and np.all(energies[ids] == 2)
                    assert idx("1010") not in ids
                    active = raw[np.ix_(ids, ids)]
                    inactive = np.eye(81)
                    inactive[ids, ids] = 0
                    check("completion orthogonality", inactive @ phase @ inactive @ phase, inactive)
                    check("normalization including idle", np.trace(raw @ inactive)+np.trace(active), 1)
                    endpoints = active[0, 0].real+active[3, 3].real
                    result = move(evolution, kron(active, matter))
                    field = np.trace(result @ kron(I4, I4, read, read))
                    predicted = endpoints*(1+x)*np.sin(time)**6/4
                    check("raw field moment", field, predicted)
                    check("reversible path", move(dag(evolution), result), kron(active, matter))
                    if time == np.pi/2:
                        out = result.reshape(4, 36, 4, 36)
                        values.append(np.stack([out[j, :, j, :] for j in range(4)]))
                    if sign == 1 and x == .25:
                        rows.append([code[1][2:], time, np.trace(active).real, active[1, 2].real,
                                     abs(k[1, 0])**2+abs(k[2, 0])**2, field.real])
                if values:
                    check("mirror matter blocks", values[0], values[1])
    save("paths.csv", "B01 time mass exchange mid_from_zero raw_field", rows)


def writer_tests():
    # All nine two-label words, keeping both inactive letters.
    c0 = np.diag([1, 1, 0])
    flags = [kron(c0, c0), kron(np.diag([1, 0, 0]), np.diag([0, 1, 0]))]
    a, b = np.eye(9)[1], np.eye(9)[3]
    swap = np.eye(9)-projector(a-b)
    rng = np.random.default_rng(2026)
    psi = rng.normal(size=(9, 9, 3))+1j*rng.normal(size=(9, 9, 3))
    psi /= np.linalg.norm(psi)
    partial = lambda z: np.einsum("ibx,iby->ixy", z, z.conj())
    for leak, flag in enumerate(flags):
        F = np.eye(81)+kron(flag, swap-np.eye(9))
        check("writer involution", F @ F, np.eye(81))
        side = (F @ psi.reshape(81, 3)).reshape(9, 9, 3)
        check("all retained matter blocks", partial(side), partial(psi))
        outs = [F @ np.kron(w, a) for w in [a, b]]
        buffers = [np.tensordot(o.reshape(9, 9), o.reshape(9, 9), axes=(0, 0))
                   for o in outs]
        check("which alternative", td(*buffers), leak)
        for index, o in enumerate(outs):
            check("writer undo", F @ o, np.kron([a, b][index], a))
    # A pulse sequence with only two-record Hamiltonians.
    K = np.outer(a, b)+np.outer(b, a)
    J = kron(np.eye(9), K)
    phase = np.eye(81)-2*kron(np.diag([1, 0, 0]), I3, np.diag([0, 1, 0]), I3)
    seq = expm(-.25j*np.pi*J) @ phase @ expm(.25j*np.pi*J) @ phase
    check("two-site conditional transport", seq @ np.kron(a, a), -1j*np.kron(a, b))
    check("two-site idle", seq @ np.kron(b, a), np.kron(b, a))

    rows = []
    for theta in np.linspace(0, np.pi/2, 17):
        v = np.cos(theta)*a+np.sin(theta)*b
        disting = td(projector(a), projector(v))
        psi = (np.kron(a, v)+np.kron(b, a))/sqrt(2)
        work = psi.reshape(9, 9) @ psi.reshape(9, 9).T
        err = td(work, projector((a+b)/sqrt(2)))
        check("complementarity", disting**2, 4*err*(1-err))
        rows.append([theta, a @ v, disting, (1+disting)/2, err])
    save("tradeoff.csv", "theta visibility trace_distance success equal_superposition_error", rows)


# Arithmetic integrals adapted from timing/check_timing.py at 08ce54f.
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


def addresses():
    qs = Fr(2), Fr(3, 2), Fr(4, 3)
    prices = {}
    for q in qs:
        info = edge(q, 64)
        check("shell convergence 48/64", edge(q, 48), info, 3e-13)
        prices[q] = info[3]
    p = edge(Fr(2), 64)[1]
    V, Z = [moment(64, (), psi).real for psi in (False, True)]
    cell = log(9/8)*log(6/5)/(18*4*(pi*pi/6)*48*V*Z**2)
    mass1, mass2 = cell*2/3, cell/3
    assert 0 < mass2 < mass1 < cell < p
    kappa = prices[qs[1]]**2/2+prices[qs[2]]**2/4
    coeff = kappa*mass1*mass2/p**2
    save("arithmetic.csv", "V Z p_full p_A p_B lambda2 lambda3_2 lambda4_3 kappa full_lower2 active_full active_A",
         [[V, Z, p, mass1, mass2, *(prices[q] for q in qs), kappa, coeff, 16*p**4, 16*mass1**4]])

    def orbit(ratios, strength, r):
        h = np.diag([float(w) for w in ratios])
        G = np.zeros_like(h, dtype=complex)
        for i, j in combinations(range(len(ratios)), 2):
            t = ratios[j]/ratios[i]
            G[j, i] = prices[t]*np.exp(1j*r*log(float(t)))
            G[i, j] = np.conj(G[j, i])
        return move(expm(1j*strength*G), h).diagonal().real

    rows = []
    for s in (.1, .3, 1, 2, 5, 10, 20, 50, 100):
        f = [Fr(1), Fr(2)]
        g = [Fr(1), Fr(3, 2), Fr(2)]
        m = orbit(f, s, .08)
        n = orbit(g, s, -.03)
        check("orbit phase cancellation", m, orbit(f, s, 0))
        check("orbit phase cancellation", n, orbit(g, s, 0))
        a = mass1*m[0]/(mass1*m[0]+mass2*n[0])
        b = mass1*m[-1]/(mass1*m[-1]+mass2*n[-1])
        gap = abs(a-b)
        odds = log(n[0]*m[-1]/(m[0]*n[-1]))
        if s == .1:
            check("address odds coefficient", odds/(s*s*kappa), 1, 4e-7)
            check("two-cell leakage coefficient", gap/(s*s*kappa), 2/9, 2e-7)
        rows.append([s, a, b, gap, odds, gap/s**2])
    save("addresses.csv", "s A_lower A_upper two_cell_TD log_odds TD_over_s2", rows)
    return kappa, coeff


def cutoff():
    """A union bound for extra vertices. Split off the first 1024 denominators."""
    Lmax = 1024
    sums, tests = [0.]*(Lmax+1), [0]*(Lmax+1)
    for b in range(1, Lmax+1):
        for a in range(1, (9*b)//4+1):
            if (6*a*a <= 5*b*b or 4*a >= 9*b or gcd(a, b) != 1 or a % 3 == 0
                    or (b == 1 and a in (1, 2))):
                continue
            factor = gcd(b, 2)**2*gcd(a*a, 48)
            assert factor <= 16
            sums[b] += factor/(a*a*b*b)
            tests[b] += 1
        assert tests[b] <= 2*b and sums[b] <= 38.4/b**3
    const = (27/8)*(pi*pi/6)
    assert const*19.2 < 107
    rows = []
    for m in [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]:
        simple = 107/m**2
        refined = const*(sum(sums[m+1:])+19.2/Lmax**2)
        assert refined < simple
        rows.append([m, sum(tests[:m+1]), simple, refined, min(1, refined)])
    save("cutoff.csv", "m candidates simple numerical_tail_bound TD_upper", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="redraw both figures")
    flags = parser.parse_args()
    print(price_tests(), "exact price certificates")
    physical_tests()
    writer_tests()
    kappa, lower = addresses()
    cutoff()
    if flags.plot:
        from figures import draw
        draw()
    print(f"Address log odds / s^2 at zero     {kappa:.10g}")
    print(f"Full first edge TD lower coefficient {lower:.10g}")
    print("Maximum absolute discrepancies")
    for name, value in errors.items():
        print(f"{name:37s}{value:.3e}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
