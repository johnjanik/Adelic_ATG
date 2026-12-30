"""Finite checks for the arithmetic generation study. Run with assertions."""
import argparse
import csv
from itertools import combinations, permutations, product
from math import comb, pi, sqrt

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.linalg import block_diag, expm

if not __debug__:
    raise SystemExit("Run without -O. Assertions supply the checks.")

errors = {}


def check(name, x, y, tol=2e-11):
    err = float(np.max(np.abs(np.asarray(x)-y)))
    assert err < tol, (name, err)
    errors[name] = max(errors.get(name, 0.), err)


def save(name, headings, rows):
    with open(name+".csv", "w", newline="", encoding="utf8") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(headings.split())
        w.writerows([[f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                      for v in row] for row in rows])


def kron(*factors):
    out = factors[0]
    for y in factors[1:]:
        out = np.kron(out, y)
    return out


def hermitian_log(M):
    d, U = np.linalg.eigh(M)
    assert min(d) > 0
    return (U*np.log(d)) @ U.conj().T


def hopping(a, b):
    L = np.diag([a, b, a], 1)
    return L+L.T


X = np.fliplr(np.eye(2))
Z = np.diag([1., -1.])
I = np.eye(2)
path = hopping(sqrt(3), 2)
mirror = np.fliplr(np.eye(4))
hypercube = sum(kron(*[X if j == i else I for j in range(3)]) for i in range(3))
isom = np.zeros((8, 4))
for i in range(8):
    w = i.bit_count()
    isom[i, w] = 1/sqrt(comb(3, w))


def paired():
    check("symmetric cube isometry", isom.T @ isom, np.eye(4))
    check("symmetric cube path", hypercube @ isom, isom @ path)
    check("centered spectrum", np.linalg.eigvalsh(path), [-3, -1, 1, 3])
    # Reflected marks keep all four T words diagonal for every working coherence.
    rows = []
    for x in (.001, .05, .2, .5, .8):
        b = np.arctanh(x)
        D = (I+x*X)/2
        G = kron(D, D, D)
        log = hermitian_log(G)
        check("pairwise logarithm", log+np.eye(8)*np.log(8*np.cosh(b)**3), b*hypercube)
        check("compressed logarithm", isom.T @ log @ isom, hermitian_log(isom.T @ G @ isom))
        for angle in (.23, 1.4, -2.61):
            z = np.exp(1j*angle)*np.sqrt(2*x)
            A = np.array([[1, z], [z.conjugate(), 2]])
            R = kron(A, A)
            O = R[1:3, 1:3]
            check("neutral compression", O/np.trace(O), D)
            assert abs(R[0, 1]) > .0001
            mixed = kron(R, np.diag([1, 1.7]), np.diag([1, 1.7]))
            ids = [int(w, 2) for w in ("0011", "0110", "1001", "1100")]
            T = mixed[np.ix_(ids, ids)]
            check("reflected clock diagonal", T, np.diag(np.diag(T)))
        for t in (pi/12, pi/4, pi/2):
            U = expm(-1j*t*log/b)
            check("modular transfer", abs(U[7, 0])**2, np.sin(t)**6)
        # Matrix units of the cyclic block. Log modular frequencies on its GNS space.
        weights = np.linalg.eigvalsh(isom.T @ log @ isom)/b
        check("right column with energy -1", weights-weights[1], [-2, 0, 2, 4])
        assert set(np.rint(np.subtract.outer(weights, weights)).astype(int).flat) == set(range(-6, 7, 2))
        rows.append([x, b, pi/(2*b), -3*np.log(np.cosh(b))/b, 1-(-3*np.log(np.cosh(b))/b)])
    save("paired", "x beta first_time scalar_relative_to_trace_in_beta_units shift_to_plus_one", rows)


def matching():
    # A permutation matches occupied endpoints {0,1,2} to {3,4,5}.
    ports = list(permutations(range(3)))
    def odd_space(p):
        return {w for w in product((0, 1), repeat=6) if all(
            w[i] != w[3+p[i]] for i in range(3))}
    subspaces = [odd_space(p) for p in ports]
    assert all(len(s) == 8 for s in subspaces)
    assert len(set.intersection(*subspaces)) == 2 and len(set.union(*subspaces)) == 20
    counts = {2: 0, 4: 0}
    for a, b in combinations(subspaces, 2):
        counts[len(a & b)] += 1
    assert counts == {2: 6, 4: 9}

    # Compare paired evolutions as states on the same twenty words.
    # Every one of the 20 vertices is connected to the shared starting point
    # by steps within a single matching. Compressing the global adjacency onto
    # any cube gives its own flip matrix.
    maps = []
    for perm in ports:
        V = np.zeros((20, 8))
        for j, word in enumerate(product((0, 1), repeat=3)):
            y = frozenset(k if word[k] else 3+perm[k] for k in range(3))
            V[shell.index(y), j] = 1
        check("pair and shell generators", V.T @ (dist == 1) @ V, hypercube)
        assert np.count_nonzero((np.eye(20)-V @ V.T) @ (dist == 1) @ V)
        maps.append(V)
    assert np.min(sum(V @ V.T for V in maps).diagonal()) >= 1
    for t in (.11, pi/4, .92, pi/2):
        v = expm(-1j*t*hypercube)[:, 0]
        for a, b in combinations(range(6), 2):
            u, w = maps[a] @ v, maps[b] @ v
            h = sum(i == j for i, j in zip(ports[a], ports[b]))
            check("matched overlap", u.conj() @ w, 1-(3-h)*(np.cos(t)*np.sin(t))**2)
            if h == 0 and t == pi/4:
                D = np.outer(u, u.conj())-np.outer(w, w.conj())
                check("midpoint trace distance", np.linalg.norm(D, "nuc")/2, sqrt(15)/4)
                check("midpoint position distance", sum(abs(D.diagonal()))/2, .75)

    def match(left, right, reverse):
        out = [None]*3
        order = np.argsort(right)
        for j, k in zip(np.argsort(left), order[::-1] if reverse else order):
            out[j] = int(k)
        return tuple(out)
    for reverse in (True, False):
        for a, b in product(ports, repeat=2):
            p = match(a, b, reverse)
            assert all(a[i] == (2-b[p[i]] if reverse else b[p[i]]) for i in range(3))
            q = match(b, a, reverse)
            assert all(q[p[j]] == j for j in range(3))
    rows = []
    for k in (2, 3, 4, 8, 12, 16, 20):
        n = 2**k
        p = ((n-1)*(n-2)/n**2)**2
        assert 1-p <= 6/n
        rows.append([k, n, p, 1-p])
    save("matching", "bits_after_leading_one buckets no_ties rejected", rows)


# The space of all weight-three words. Each point is its set of occupied sites.
shell = list(map(frozenset, combinations(range(6), 3)))
dist = np.array([[len(x-y) for y in shell] for x in shell])
sizes = [1, 5, 9, 5]


def modes(x):
    return [(1+x)*(1+8*x+x*x), (1-x)*(1+4*x+x*x),
            (1-x)**2*(1+x), (1-x)**3]


def full_identities():
    A = [sp.Matrix((dist == j).astype(int)) for j in range(4)]
    z = sp.symbols("z")
    M = sum((z**j*mat for j, mat in enumerate(A)), sp.zeros(20))
    vals = [9, 3, -1, -3]
    layers = sp.zeros(20, 4)
    for i, k in enumerate(dist[0]):
        layers[i, k] = sp.Rational(1, comb(3, k))
    assert layers.T*layers == sp.eye(4)
    assert layers.T*A[1]*layers == sp.Matrix([[0, 3, 0, 0], [3, 4, 4, 0],
                                              [0, 4, 4, 3], [0, 0, 3, 0]])
    for k, val in enumerate(vals):
        E = sp.eye(20)
        for other in vals:
            if other != val:
                E = E*(A[1]-other*sp.eye(20))/(val-other)
        assert E*E == E and E.trace() == sizes[k]
        assert E[0, 0] == sp.Rational(sizes[k], 20)
        assert A[3]*E == (-1)**k*E
        assert (M*E-modes(z)[k]*E).expand().is_zero_matrix
    logs = [sp.log(v) for v in modes(z)]
    deriv = sum((-1)**j*w*sp.diff(a, z) for j, (a, w) in enumerate(zip(logs, sizes)))/20
    assert sp.factor(deriv-12*z**2/((1-z*z)*(1+4*z+z*z)*(1+8*z+z*z))) == 0
    gaps = [logs[i]-logs[i+1] for i in range(3)]
    jets = sp.Matrix([[g.diff(z, n).subs(z, 0)/sp.factorial(n) for n in (1, 2, 3)]
                      for g in gaps])
    assert jets.det() != 0 and jets[:, 0] == sp.Matrix([6, 4, 2])
    poly = sum((-1)**(i+j)*sizes[i]*sizes[j]*sp.chebyshevt(abs(vals[i]-vals[j])//2, z)
               for i, j in product(range(4), repeat=2))/400
    assert sp.factor(poly.diff(z)) == -3*(z-1)**2*(2*z+1)**2*(4*z+1)/10
    assert poly.subs(z, -sp.Rational(1, 4)) == sp.Rational(625, 1024)
    a, b = sp.symbols("a b")
    assert sp.expand(25*(a+b)**2-5*(a**2+b**2)-10*(2*a+b)*(a+2*b)) == 0


def global_tests():
    full_identities()
    mp.mp.dps = 70
    rows = []
    for text in (".2", ".05", ".01", ".001", ".0001", ".00001", ".00000003"):
        x = mp.mpf(text)
        lam = [mp.log(v) for v in modes(x)]
        g1, g2, g3 = [lam[i]-lam[i+1] for i in range(3)]
        d = g2-2*g3
        direct = sum((-1)**j*m*l for j, (m, l) in enumerate(zip(sizes, lam)))/20
        assert d < 0 < direct and abs(g1-3*g3-4*d-20*direct) < mp.mpf("1e-59")
        # Choose an odd integer nearest g3/|d|.
        integer = 2*int(mp.floor(g3/(2*abs(d))))+1
        assert abs(integer-g3/abs(d)) <= 1
        T = mp.pi*integer/g3

        def likelihood(t):
            return abs(sum((-1)**j*m*mp.exp(-1j*t*l)
                           for j, (m, l) in enumerate(zip(sizes, lam)))/20)**2
        t0 = mp.pi/g3
        assert abs(t0-mp.pi/(2*mp.atanh(x))) < mp.mpf("1e-50")
        if x >= mp.mpf(".001"):
            H = hermitian_log(float(x)**dist)
            check("global complement coefficient", H[-1, 0], float(direct))
            check("global spectrum", np.linalg.eigvalsh(H),
                  np.repeat(list(map(float, lam)), sizes)[::-1])
            check("global common sample", abs(expm(-1j*.8*H)[-1, 0])**2,
                  float(likelihood(mp.mpf(".8"))))
        if x < mp.mpf(".001"):
            assert abs(direct/x**3-4) < .01
            assert abs(T*x**2-mp.pi/6) < .002 and 1-likelihood(T) < 1000*x*x
        rows.append([text, integer]+[mp.nstr(v, 15) for v in
                    (direct, direct/x**3, t0, likelihood(t0), T, T*x**2, 1-likelihood(T))])
    save("global", "x odd gamma gamma_over_x3 paired_time global_success_at_paired_time "
         "late_time scaled_late_time global_late_error", rows)


def marked():
    # The endpoint moments force the four binomial weights at width*time=3*pi.
    A = sp.Matrix([[1]*4]+[[(-1)**k*(2*k-3)**n for k in range(4)] for n in range(3)])
    assert 8*A.inv()[:, 0] == sp.Matrix([1, 3, 3, 1])
    # Locality on the four-record T code. X and Z act on an additional neutral doublet.
    P = [np.eye(4)[:, [i]] for i in range(4)]
    e = [kron(v, I) for v in P]
    F = np.hstack([e[0], (e[1] @ Z+e[2] @ X)/sqrt(2),
                   (e[1] @ Z-e[2] @ X)/sqrt(2), e[3] @ X @ Z])
    check("incident basis unitary", F.T @ F, np.eye(8))
    check("anticommutator", X @ Z + Z @ X, 0)
    results = []
    for r in (3, 7, 11, 27):
        a, b = sqrt(r), r-1
        L = hopping(a, b)
        H = np.eye(4)+L
        check("alternative spectrum", np.linalg.eigvalsh(H), [1-r, 0, 2, 1+r])
        check("literal reversal", expm(-1j*pi*H/2), mirror)
        for j in (1, 2):
            check("vanishing early amplitude", np.linalg.matrix_power(H, j)[3, 0], 0)
        check("third-order coefficient", np.linalg.matrix_power(H, 3)[3, 0], a*a*b)
        K = (a/sqrt(2))*(kron(X, I, X)+kron(I, X, Z)) + (b/2)*(
            kron(Z, I, I)-kron(I, Z, I))
        check("two record arrows with matter", K, F @ kron(L, I) @ F.T)
        check("transfer with matter", expm(-.5j*pi*(np.eye(8)+K)), F @ kron(mirror, I) @ F.T)
        # Link gates of the previous circuit preserve all timing probabilities.
        C = block_diag(I, X)
        S = np.eye(4)[[0, 2, 1, 3]]
        turn = np.eye(3)[[0, 2, 1]]
        sx = kron(S, np.eye(9))
        for sign in (1, -1):
            plus = (np.eye(4)+sign*kron(X, I))/2
            minus = np.eye(4)-plus
            u = (kron(plus, np.eye(9))+kron(minus, turn, np.eye(3))) @ kron(C, np.eye(9))
            v = kron(plus, np.eye(9))+kron(minus, np.eye(3), turn)
            D = kron(C.T, np.eye(9)) @ sx @ v @ sx @ u
            W = block_diag(np.eye(36), u, sx @ u, D)
            marked_H = W @ kron(H, np.eye(36)) @ W.T
            check("full matter mirror", expm(-1j*pi*marked_H/2),
                  W @ kron(mirror, np.eye(36)) @ W.T)
            # Test the restricted tilt for nonzero label motion.
            for alpha in (-.06, .03):
                Y = expm(-alpha*marked_H).reshape(4, 36, 4, 36)
                K0 = expm(-alpha*H)
                assert abs(K0[1, 2]) > .04
                check("timed tilt", Y[1, :, 2, :], K0[1, 2]*sx)
                check("untimed tilt", np.trace(Y, axis1=0, axis2=2), np.trace(K0)*np.eye(36))
        def p(t):
            return abs(expm(-1j*t*H)[3, 0])**2
        results.append([r, a, b, (r*b/6)**2, r, p(pi/8), p(pi/4), p(pi/2)])
    save("marked", "outer_frequency end_link center_link coefficient_order_six "
         "width_time_over_pi probability_pi_8 probability_pi_4 probability_pi_2", results)



def return_law():
    # Distinct and overlapping spectral ladders with hidden energy offsets.
    # Reconstruct the endpoint matrix measures from the whole generator.
    rng = np.random.default_rng(691)
    offsets = np.array([1, 1, 5, 9, 17])
    d = len(offsets)
    def random_unitary(d):
        z = rng.normal(size=(d, d))+1j*rng.normal(size=(d, d))
        return np.linalg.qr(z)[0]

    Q = random_unitary(d)
    W = block_diag(Q, random_unitary(2*d), random_unitary(d))
    H = W @ (kron(path, np.eye(d))+kron(np.eye(4), np.diag(offsets))) @ W.conj().T
    eigs, U = np.linalg.eigh(H)
    assert round(eigs[-1]-eigs[0]) == 22
    check("offset spectrum", eigs, np.rint(eigs))
    for t in np.linspace(-.4, 2., 11):
        V = expm(-1j*t*H)
        check("offset success", np.linalg.norm(V[-d:, :d])**2/d, np.sin(t)**6)
        check("offset return", np.linalg.norm(V[:d, :d])**2/d, np.cos(t)**6)

    A = {}
    for k in sorted(set(np.rint(eigs).astype(int))):
        R = U[:d, np.isclose(eigs, k)]
        A[k] = R @ R.conj().T
    rows = []
    residual = np.eye(d)
    for k, M in A.items():
        for j, N in A.items():
            if abs(k-j) not in (0, 2, 4, 6):
                check("forbidden frequency", M @ N, 0)
        T = residual @ M @ residual
        l, vecs = np.linalg.eigh(T)
        if max(l) < 1e-9:
            continue
        vecs = vecs[:, l > 1e-9]
        R = vecs @ vecs.conj().T
        for j, B in A.items():
            w = {0: 1., 2: 3., 4: 3., 6: 1.}.get(j-k, 0)/8
            check("binomial ladder splitting", B @ R, w*R)
        original = Q[:, offsets == k+3]
        check("offset subspace recovered", R, original @ original.conj().T)
        residual = residual - R
        rows.append([k, k+3, vecs.shape[1], k+6])
    check("all ladders accounted for", residual, 0)
    save("offsets", "lowest center multiplicity highest", rows)


def square():
    # Place the ratio-two real phase on a second link, evaluated on the
    # reflected first record. A common phase at a matched address gauges out.
    shift = 3*np.log(2)**2
    rows = []
    for kind, angle in (("independent", 0.), ("cross_phase", shift),
                        ("inverted", -shift), ("sign", pi)):
        phase = np.exp(1j*angle)
        H = np.diag([0, 2, -2, 0]).astype(complex)
        H[1, 0] = H[2, 0] = H[3, 1] = 1
        H[3, 2] = phase
        H = H+np.tril(H, -1).conj().T
        q = (H@H)[3, 0]
        check("two paths with a phase", q, 1+phase)
        check("fourth order probability", abs(q/2)**2, np.cos(angle/2)**2)
        rows.append([kind, angle, abs(q/2)**2])
    save("square", "phase_rule radians fourth_order_for_unit_links", rows)
    W = block_diag(1., np.array([[1, 1], [1, -1]])/sqrt(2), 1.)
    for r in (3, 7, 11):
        K = sqrt(r/2)*(kron(X, I)+kron(Z, X))+(r-1)/2*(kron(Z, I)-kron(I, Z))
        check("signed square", K, W @ hopping(sqrt(r), r-1) @ W.T)
        for t in (.2, .56, .9, 1.1):
            V = expm(-1j*t*K)
            check("square contrast", abs(V[1, 0]), abs(V[1, 3]))

    # sharp operator-norm lower bound on the link between the marked words
    rng = np.random.default_rng(490)
    table = []
    for m in (1, 2, 5, 9):
        J = np.eye(m)
        for kind in ("aligned", "balanced", "complex", "mixed"):
            if kind == "mixed":
                x = rng.normal(size=(2*m, 2*m))+1j*rng.normal(size=(2*m, 2*m))
                W = np.linalg.qr(x)[0]
            else:
                C = {"aligned": I, "balanced": np.array([[1, 1], [1, -1]])/sqrt(2),
                     "complex": (I+1j*X)/sqrt(2)}[kind]
                W = kron(C, J)
            Pi = W[:m, :].conj().T @ W[:m, :]
            M = np.trace(Pi.reshape(2, m, 2, m), axis1=1, axis2=3)/m
            f, g = (M[0, 0]-M[1, 1]).real, 2*M[0, 1].imag
            H = W @ kron(2*X, J) @ W.conj().T
            link = np.linalg.norm(H[:m, m:], 2)
            bound = 2*np.hypot(f, g)
            assert link+1e-12 >= bound
            if m == 1 or kind != "mixed":
                check("sharp middle link", link, bound)
            B = block_diag(J, W, J)
            K = B @ kron(path+np.eye(4), J) @ B.conj().T
            V = expm(-1j*pi*K/2)
            check("middle terminal", V[m:3*m, m:3*m], H/2)
            for t in (.31, .78, .99):
                V = expm(-1j*t*K)
                diff = (np.linalg.norm(V[m:2*m, :m])**2-np.linalg.norm(V[m:2*m, -m:])**2)/m
                mid = 3*(np.sin(t)*np.cos(t))**2
                check("contrast from the middle", diff, mid*(f*np.cos(2*t)+g*np.sin(2*t)))
                assert abs(diff) <= mid*link/2+1e-12
            table.append([m, kind, f, g, link, bound])
    save("link", "multiplicity basis f g physical_link_norm forced_lower_bound", table)


def symmetry():
    # Average the first-motion rays over the six possible matchings.
    rays = []
    for p in permutations(range(3)):
        rays.append(np.eye(3)[list(p)].ravel()/sqrt(3))
    R = np.array(rays)
    check("six matching average", R.mean(axis=0), np.ones(9)/(3*sqrt(3)))
    B = R.T @ R/6
    check("six matching moment", np.linalg.eigvalsh(B), [0]*4+[1/6]*4+[1/3])
    check("leading symmetric direction", B @ np.ones(9), np.ones(9)/3)
    # Even the ordered matter swap has a nonzero character. Test both
    # the sharp lower bound and the balanced exception.
    rng = np.random.default_rng(776)
    rows = []
    for name, S in (("spectator", np.eye(1)), ("ordered", np.eye(4)[[0, 2, 1, 3]]),
                    ("ordered_and_probes", kron(np.eye(4)[[0, 2, 1, 3]], np.eye(9))),
                    ("balanced", Z)):
        d = len(S)
        J = np.eye(d)
        N = kron(I, S)
        M = kron(X, S)
        swap = block_diag(S, M, S)
        for kind in ("straight", "mixed", "intertwined"):
            if kind == "intertwined":
                if np.trace(S):
                    continue
                # V^* M V = I tensor S. The path middle matrix commutes
                # with the same action in path coordinates.
                eigen, basis = np.linalg.eigh(M)
                V = basis[:, [2, 0, 3, 1]]
                check("balanced intertwiner", V.T @ M @ V, N)
            elif kind == "mixed":
                u = rng.normal(size=M.shape)+1j*rng.normal(size=M.shape)
                V = np.linalg.qr(u)[0]
            else:
                V = np.eye(2*d)
            W = block_diag(J, V, J)
            H = W @ kron(path+np.eye(4), J) @ W.conj().T
            defect = np.linalg.norm(H @ swap-swap @ H, 2)
            incident = sqrt(3)*np.linalg.norm(M @ V-V @ N, 2)
            if np.trace(S):
                check("forced symmetry loss", incident, 2*sqrt(3))
                assert defect >= 2*sqrt(3)-2e-12
            if kind == "straight":
                check("sharp symmetry loss", defect, 2*sqrt(3))
            if kind == "intertwined":
                check("balanced exception", defect, 0.)
                for t in (.46, .7, 1.21):
                    U = expm(-1j*t*H)
                    check("balanced contrast", np.linalg.norm(U[d:2*d, :d]),
                          np.linalg.norm(U[d:2*d, -d:]))
            rows.append([name, d, int(np.trace(S)), kind, incident, defect])
    save("symmetry", "matter dimension character basis incident_commutator full_commutator", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="redraw the vector illustrations")
    args = parser.parse_args()
    paired()
    matching()
    global_tests()
    marked()
    return_law()
    square()
    symmetry()
    if args.plot:
        from figures import draw
        draw()
    print("Exact shell identities, moment conditions and matching tests passed.")
    print("Maximum absolute discrepancies in matrix identities")
    for k, v in errors.items():
        print(f"{k:38s}{v:.3e}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
