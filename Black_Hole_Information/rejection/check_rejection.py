"""Exact finite cuts and modular tests for the rejected-sector study."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log2, sqrt

import numpy as np
from scipy.linalg import expm
from sympy import Matrix, SparseMatrix

if not __debug__:
    raise SystemExit("Run without -O. The checks need assertions.")

errors = {}


def check(label, a, b, tol=3e-12):
    err = float(np.max(np.abs(np.asarray(a)-b)))
    assert err < tol, (label, err)
    errors[label] = max(errors.get(label, 0.), err)


def save(name, fields, rows):
    with open(name, "w", newline="", encoding="utf8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x
                             for x in row])


binary = ["".join(s) for s in product("01", repeat=4)]
codes = {"C": ["0011", "0101", "1001", "1100"],
         "T": ["0011", "0110", "1001", "1100"]}


def weight(w):
    return w.count("1")


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def failure_links(code, width):
    rejected = sorted(set(binary)-set(code))
    cells, edges = [], set()
    for S in combinations(range(4), width):
        for value in product("01", repeat=width):
            cell = {w for w in binary if all(w[i] == v for i, v in zip(S, value))}
            if cell.isdisjoint(code):
                cells.append(cell)
                edges.update((x, y) for x, y in combinations(sorted(cell), 2)
                             if hamming(x, y) == 1)
    dist = np.full((12, 12), 100)
    np.fill_diagonal(dist, 0)
    for x, y in edges:
        i, j = rejected.index(x), rejected.index(y)
        dist[i, j] = dist[j, i] = 1
    for k in range(len(dist)):
        dist = np.minimum(dist, dist[:, k, None]+dist[None, k, :])
    sizes = Counter(tuple(np.where(row < 100)[0]) for row in dist)
    assert all(len(g) == n for g, n in sizes.items())
    return rejected, cells, edges, sorted(sizes.values()), int(dist[dist < 100].max())


def cube_tests():
    rows = []
    for name, code in codes.items():
        for k in [1, 2, 3]:
            r, cells, edges, sizes, diam = failure_links(code, k)
            uncovered = set(r)-set().union(*cells)
            expected = [1]*12 if k == 1 else ([1, 1, 10] if k == 2 and name == "C" else [12])
            assert sizes == expected
            if k == 2 and name == "C":
                assert uncovered == {"0001", "1101"}
            rows.append([name, k, len(cells), len(edges), "|".join(map(str, sizes)),
                         diam, "|".join(sorted(uncovered)) or "-"])
        eqs = []
        for w, x, y, z in product(r, repeat=4):
            if weight(w)+weight(x) != weight(y)+weight(z):
                continue
            eqs.append([int(w == v)+int(x == v)-int(y == v)-int(z == v) for v in r])
        # The nullspace of the replicated stationary constraints is span{1,N}.
        mat = Matrix(sorted(set(tuple(row) for row in eqs)))
        assert mat.rank() == 10 and not any(mat*Matrix(list(map(weight, r))))
        for degree in (2, 3):
            terms = [s for j in range(degree+1) for s in combinations(range(4), j)]
            design = [[int(all(w[i] == "1" for i in s)) for s in terms]
                      for w in binary if w not in ("0001", "1101")]
            assert len(terms)-Matrix(design).rank() == degree-2
            if name == "C":
                # Permit an unknown common scalar on the covered component.
                baseline = Matrix([int(w not in code) for w in binary
                                   if w not in ("0001", "1101")])
                rank = Matrix(design).row_join(baseline).rank()
                assert len(terms)+1-rank == 2*(degree-2)
    save("failures.csv", "clock width cells edges component_sizes max_finite_distance uncovered", rows)


def cut_rank(terms, left):
    rows, cols, entries = {}, {}, {}
    for key, value in terms.items():
        if value:
            rk = tuple(key[i] for i in left)
            ck = tuple(t for i, t in enumerate(key) if i not in left)
            coord = (rows.setdefault(rk, len(rows)), cols.setdefault(ck, len(cols)))
            entries[coord] = value
    return int(SparseMatrix(len(rows), len(cols), entries).rank())


def unit(dst, src):
    return tuple(i+j for i, j in zip(dst, src))


def coeffs(u, v, sign=lambda m: 1, pulse_phase=False, activate=True):
    # Label matrix units and each remainder are independent. For the pulse
    # sign split each balancing remainder into low (l) and high (h) parts.
    out = defaultdict(F)
    for w in product("01r", "01r", *([("01lh" if pulse_phase else "01r")]*2)):
        z = sign(tuple(int(x not in "01") for x in w))
        if pulse_phase and w[2] in "1l" and w[3] in "0h":
            z *= -1
        out[unit(w, w)+("I",)] += z
    if not activate:
        return out
    states = [{"0011": 1}, {"0101": u[0], "0110": u[1]},
              {"1001": v[0], "1010": v[1]}, {"1100": 1}]
    for i, state in enumerate(states):
        for a, amp in state.items():
            for b, weights in state.items():
                out[unit(a, b)+("I",)] -= amp*weights
            for b, weights in states[3-i].items():
                out[unit(b, a)+("D" if i in (0, 3) else "S",)] += amp*weights
    return out


A, B = (1, 0), (0, 1)
vectors = {"a": A, "b": B, "u": (F(3, 5), F(4, 5)), "v": (F(-4, 5), F(3, 5)),
           "r": (F(12, 13), F(5, 13))}
cuts = list(combinations(range(4), 2))


def prices():
    rows = []
    for (ku, u), (kv, v) in product(vectors.items(), repeat=2):
        assert sum(a*a for a in u) == sum(b*b for b in v) == 1
        terms = coeffs(u, v)
        ranks = [cut_rank(terms, side) for side in cuts]
        count = int(all(u))+int(all(v))
        low, upper = [(8 if u == v else 9,)*2, (13, 13), (17, 19)][count]
        assert max(ranks) == low, (ku, kv, ranks)
        for sign in (lambda m: (-1)**(m[0]*m[1]), lambda m: (-1)**sum(m),
                     lambda m: (-1)**(m[0]*m[1]+m[2]*m[3])):
            signed = coeffs(u, v, sign)
            assert max(cut_rank(signed, side) for side in cuts) >= low
        dot = sum(x*y for x, y in zip(u, v))
        rows.append([ku, kv, sqrt(1-float(dot**2)), *ranks, low, upper])
    save("prices.csv", "first second distinguishability W1W2 W1B1 W1B2 W2B1 W2B2 B1B2 lower upper", rows)
    witness = coeffs(A, A, pulse_phase=True)
    assert cut_rank(witness, (0, 2)) == 9
    assert cut_rank(coeffs(A, A, pulse_phase=True, activate=False), (2,)) == 2
    return len(rows)


def sign_tests():
    cases = Counter()
    masks = list(product((0, 1), repeat=4))
    mixed = [(0, 2), (0, 3)]
    def split(signs, left):
        right = tuple(i for i in range(4) if i not in left)
        grid = np.empty((len(signs), 4, 4), dtype=np.int16)
        for k, m in enumerate(masks):
            grid[:, 2*m[left[0]]+m[left[1]], 2*m[right[0]]+m[right[1]]] = signs[:, k]
        return grid

    # There are few distinct normalized sign matrices. Use exact ranks for
    # all of them after normalizing each row and column by its first sign.
    signs = np.ones((32768, 16), dtype=np.int16)
    signs[:, 1:] = 1-2*((np.arange(32768)[:, None] >> np.arange(15)) & 1)
    def ranks(grid):
        norm = grid*grid[:, :1, :]*grid[:, :, :1]
        # The first entry always equals 1.
        unique, pos = np.unique(norm.reshape(len(grid), 16), axis=0, return_inverse=True)
        lookup = np.array([Matrix(m.reshape(4, 4).tolist()).rank() for m in unique], int)
        return lookup[pos.reshape(-1)]
    a, b = [ranks(split(signs, left)) for left in mixed]
    factors = signs[:, [8, 4, 2, 1]]
    factored = np.prod(factors[:, None, :]**np.asarray(masks)[None, :, :], axis=2)
    assert np.array_equal((a == 1) & (b == 1), (signs == factored).all(axis=1))
    assert ((a == 1) & (b == 1)).sum() == 16
    cases.update(zip(a.tolist(), b.tolist()))
    rows = []
    for (i, j), n in sorted(cases.items()):
        representative = signs[np.flatnonzero((a == i) & (b == j))[0]]
        symbol = dict(zip(masks, representative.tolist()))
        t = coeffs(A, A, symbol.get)
        assert [cut_rank(t, s) for s in mixed] == [7+i, 7+j]
        rows.append([i, j, n, 7+max(i, j)])
    save("signs.csv", "rank_13 rank_14 count cut_lower", rows)
    return sum(cases.values())


# Active matter gates from the preceding balance study (9003f2f).
def kron(*ops):
    m = ops[0]
    for op in ops[1:]:
        m = np.kron(m, op)
    return m


I, I3, I4 = (np.eye(j) for j in (2, 3, 4))
X = I[::-1]
P, Q = np.diag([1, 0]), np.diag([0, 1])
S = I4[[0, 2, 1, 3]]
turn = I3[[0, 2, 1]]  # vacuum fixed, two probe positions exchanged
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


def modular_tests():
    # Work on the common active coordinates. The rejected terms are scalar
    # on matter and are treated exactly as orthogonal blocks.
    paths = [clock_path(sign)[0]+np.eye(144) for sign in (-1, 1)]
    symmetric = [(y+S@y@S)/2 for y in np.eye(16).reshape(16, 4, 4)]
    assert np.linalg.matrix_rank(np.array(symmetric).reshape(16, -1)) == 10
    timed = np.eye(4)
    timed[1, 2] = timed[2, 1] = 1
    rows = []
    for a in (-.8, -.2, 0, .2, .8):
        ratios = [expm(-a*h).reshape(4, 36, 4, 36) for h in paths]
        k = expm(-a*(ladder+I4))
        for mat in ratios:
            untimed = np.trace(mat, axis1=0, axis2=2)
            check("untimed ratio scalar", untimed, np.trace(k)*Id)
        d = (sum(ratios)/2*timed[:, None, :, None]).reshape(144, 144)
        check("middle coefficient", d[72:108, 36:72], k[2, 1]*kron(S, I3, I3))
        for x in symmetric:
            op = kron(I4, x, I3, I3)
            check("shared action", d @ op-op @ d, 0)
        ordered = kron(I4, X, I, I3, I3)
        speed = np.linalg.norm(d @ ordered-ordered @ d, 2)
        check("ordered commutator", speed, 2*abs(k[2, 1]))
        if a:
            assert speed > .1
        rows.append([a, k[2, 1], speed, np.linalg.eigvalsh(d)[0]])
    save("overlap.csv", "tilt K21 ordered_commutator min_active_ratio", rows)


def physical_signs():
    # Use separate low and high parts of the remainders on all four sites.
    # Lower and upper on W are positive in r, lower on B positive, upper negative.
    rows = []
    for name, code in codes.items():
        for level in ("idle", "one", "two", "balancing"):
            if name == "T" and level == "balancing":
                continue
            t = defaultdict(F)
            t.update({k: v for k, v in coeffs(A if name == "C" else B, A).items()
                      if "rr" not in k})
            witness = {}
            for raw in product("01lh", repeat=4):
                neg = [x == "l" or (i >= 2 and x == "1") for i, x in enumerate(raw)]
                flip = {"idle": False, "one": neg[0], "two": neg[0] and neg[1],
                        "balancing": neg[2] and not neg[3]}[level]
                w = "".join(raw)
                assert not (flip and w in code)
                witness[w] = -1 if flip else 1
                t[unit(w, w)+("I",)] = witness[w]-int(w in code)
            rank = max(cut_rank(t, cut) for cut in cuts)
            target = (8 if name == "C" else 9)+int(level in ("two", "balancing"))
            assert rank == target
            if level == "balancing":
                assert witness["0010"] == -witness["0001"]
            if level == "one":
                assert witness["lh00"] == -witness["hl00"]
            if level == "two":
                assert witness["ll00"] == -witness["hl00"]
            rows.append([name, level, rank, log2(rank)])
    save("extensions.csv", "clock rejected_phase rate_base bits", rows)


def parity_test():
    a = np.ones((5, 5), dtype=int)
    a[:4, :4] -= np.eye(4, dtype=int)
    assert Matrix(a).det() % 2 == 1
    # Every signed variant of the 12 off-graph binary entries.
    for signs in product((-1, 1), repeat=12):
        test = a.copy()
        test[:4, :4][~np.eye(4, dtype=bool)] = signs
        # This row operation gives four pivots in the top block and
        # zeroes its last column over F_2. The last row ends in one.
        assert np.array_equal((test[:4]-test[4]) % 2, np.eye(4, 5, dtype=int))


def rotated_transfer():
    # T has four different balancing words. Keep every input including failures.
    # The extra operator on the matter site has blocks z*S-I and -z*S-I.
    rows = []
    for n in [0, 1, 2, 4, 10, 100, 10000, None]:
        t = F(n, n+1) if n is not None else F(1)
        z, f = 2*t/(1+t*t), (1-t*t)/(1+t*t)
        signed = coeffs(B, A)
        for j in (1, 2):
            v, w = codes["T"][j], codes["T"][3-j]
            signed[unit(w, v)+("S",)] = f
            signed[unit(v, v)+("S",)] = z if j == 1 else -z
        r = cut_rank(signed, (0, 1))
        assert r == (7 if f == 0 else 9)
        assert z*z+f*f == 1
        if f == 0:
            # Add the one-body terms 2(Q_W1 + Q_B1 - I) to the generator.
            # The resulting terminal phase is a product on the whole input.
            def phase(w):
                return 1 if (w[0] == "1") != (w[2] == "1") else -1

            assert all(phase(w) == 1 for w in codes["T"])
            assert phase("0010") == -phase("0001")
            changed = {k: v*phase("".join(pair[0] for pair in k[:4]))
                       for k, v in signed.items()}
            assert max(cut_rank(changed, side) for side in cuts) == 7
            assert all(k[0][0] == k[0][1] and k[2][0] == k[2][1]
                       for k in changed if changed[k] != signed[k])
        rows.append([str(t), str(z), str(f), float(f*f), r, log2(r)])
    save("rotation.csv", "tan_theta z f transition_probability base bits", rows)

    L = I4.copy()
    L[1:3, 1:3] = np.array([[1, 1], [-1, 1]])/sqrt(2)
    rotate = kron(L, Id)
    # Conditional weights when bv : du = 2 : 3 in the product pulse.
    clock = np.diag([.16, .24, .24, .36])
    rng = np.random.default_rng(81)
    chi = rng.standard_normal(36)+1j*rng.standard_normal(36)
    state = kron(clock, np.outer(chi, chi.conj())/np.vdot(chi, chi))
    data = []
    for sign in (1, -1):
        h, mirror = clock_path(sign)
        h = h+np.eye(144)
        other = rotate @ h @ rotate.T
        ordered = kron(I4, X, I, I3, I3)
        S4 = kron(S, I3, I3)
        check("isospectral paths", np.linalg.eigvalsh(h), np.linalg.eigvalsh(other))
        check("rotated middle generator link", other[36:72, 72:108], 0)
        check("rotated middle generator diagonal", other[36:72, 36:72], Id+2*S4)
        for a in (.25, -.4):
            k = expm(-a*other).reshape(4, 36, 4, 36)
            untimed = np.trace(k, axis1=0, axis2=2)
            check("rotated untimed ratio", untimed, np.eye(36)*np.trace(untimed)/36)
            mask = I4.copy()
            mask[1, 2] = mask[2, 1] = 1
            d = (k*mask[:, None, :, None]).reshape(144, 144)
            for y in np.eye(16).reshape(16, 4, 4):
                test = kron(I4, (y+S@y@S)/2, I3, I3)
                check("rotated agreement", d @ test-test @ d, 0)
            assert np.linalg.norm(d @ ordered-ordered @ d) > .1
        for tick in range(9):
            time = tick*np.pi/16
            U, R = (expm(-1j*time*K) for K in (h, other))
            check("conjugated evolution", R, rotate @ U @ rotate.T)
            outputs = [(g @ state @ g.T.conj()).reshape(4, 36, 4, 36) for g in (U, R)]
            partials = [np.trace(y, axis1=0, axis2=2) for y in outputs]
            check("matter state", *partials)
            for i in (0, 3):
                check("endpoint blocks", outputs[0][i, :, i, :], outputs[1][i, :, i, :])
            def probability(g, i, j):
                b = g[36*i:36*i+36, 36*j:36*j+36]
                return float(np.linalg.norm(b, "fro")**2/36)
            s, c = np.sin(time), np.cos(time)
            for g in (U, R):
                check("endpoint transfer", probability(g, 3, 0), s**6)
            check("middle transition", probability(U, 2, 1), s**2*(2*c*c-s*s)**2)
            check("rotated middle transition", probability(R, 2, 1), 0)
            for i in (1, 2):
                check("rotated endpoint to middle", probability(R, i, 0), 1.5*s*s*c*c)
            if tick == 2:
                # On T count changed matter blocks at an intermediate time.
                base = lambda g: 1+sum(
                    np.linalg.norm((g-np.eye(144))[36*i:36*i+36, 36*j:36*j+36]) > 1e-9
                    for i, j in product(range(4), repeat=2))
                assert base(U) == 17 and base(R) == 15
            if tick == 8:
                check("rotated mirror diagonal 1", R[36:72, 36:72], S4)
                check("rotated mirror diagonal 2", R[72:108, 72:108], -S4)
                for i in range(4):
                    check("all final position blocks", outputs[0][i, :, i, :], outputs[1][i, :, i, :])
            if sign == 1:
                data.append([tick, probability(U, 3, 0), probability(U, 2, 1),
                             probability(R, 2, 1), probability(R, 1, 0),
                             np.max(abs(partials[0]-partials[1]))])
    save("paths.csv", "time_pi_over_16 p30 p21_original p21_rotated p10_rotated matter_max_error", data)


def endpoint_test():
    # Start separately at the two endpoints, with tracial matter in each.
    # Use the full endpoint gate to pair the nontracial inputs as well.
    rows = []
    tick = .5*np.arccos(1/sqrt(3))
    Z = kron(np.diag([0, 1, 0, 0]), Id)
    for sign in (-1, 1):
        h, mirror = clock_path(sign)
        D = mirror[108:, :36]
        e = np.eye(36, dtype=complex)[:, 1]
        pair = [e, D @ e]
        for tangent in (0., .5, .9, 1., 2.):
            f = (1-tangent**2)/(1+tangent**2)
            L = I4.copy()
            L[1:3, 1:3] = np.array([[1., tangent], [-tangent, 1.]])/sqrt(1+tangent**2)
            R = kron(L, Id)
            H = R @ (h+np.eye(144)) @ R.T
            end = expm(-1j*np.pi/2*H)
            step = expm(-1j*tick*H)
            bound = np.linalg.norm(Z-end.conj().T @ Z @ end, 2)
            check("endpoint contrast norm", bound, abs(f))
            for i, j in ((1, 2), (2, 1)):
                block = end[36*i:36*i+36, 36*j:36*j+36]
                check("endpoint contrast directions", np.linalg.norm(block, 2), bound)
            def prob(i, j, psi=None):
                a = step[36*i:36*i+36, 36*j:36*j+36]
                if psi is not None:
                    return float(np.linalg.norm(a @ psi)**2)
                return float(np.linalg.norm(a, "fro")**2/36)
            pmid = prob(1, 0)+prob(2, 0)
            delta = prob(1, 0)-prob(1, 3)
            check("endpoint visit", pmid, .5)
            check("endpoint contrast", delta, f/(2*sqrt(3)))
            check("paired matter contrast", prob(1, 0, pair[0])-prob(1, 3, pair[1]), delta)
            assert abs(delta) <= pmid*bound+1e-12
            if sign == 1:
                # The exact contrast vanishes at tangent one.
                if f == 0:
                    delta = 0.
                rows.append([tangent, f, prob(1, 0), prob(1, 3), delta, pmid,
                             (delta/pmid)**2, f*f])
    save("endpoints.csv", "tan_theta f p10 p13 contrast middle_mass lower_probability actual", rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plot", action="store_true", help="also redraw both figures")
    args = p.parse_args()
    cube_tests()
    print("Exact balancing examples", prices())
    print("Normalized availability signs", sign_tests())
    modular_tests()
    physical_signs()
    rotated_transfer()
    parity_test()
    endpoint_test()
    if args.plot:
        from figures import draw
        draw()
    print("Maximum absolute discrepancies")
    for name, value in errors.items():
        print(f"{name:37s}{value:.3e}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
