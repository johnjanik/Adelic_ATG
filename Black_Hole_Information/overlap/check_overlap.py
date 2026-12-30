"""Finite matrix and exhaustive sign checks for the modular overlap study.

Use the working directory of the study. No assertions are optional.
Form the equilibrium path from its gated links before restricting any state.
"""
import argparse
import csv
from itertools import product
from math import cos, pi, sqrt

import numpy as np
from scipy.linalg import expm

I = np.eye(2)
I4 = np.eye(4)
X = I[::-1]
Z = np.diag([1, -1])
P, Q = (I + Z) / 2, (I - Z) / 2
V = np.array([[0, 0], [1, 0]])
Y = 1j * (V - V.T)
signs = (-1, 1)
a0 = 0.4
N, phi = 0.5, pi / 3
cf = 1 / (1 + 2 * N * (1 + N) * (1 - cos(phi)))
turn = np.array([[cf, -sqrt(1 - cf**2)], [sqrt(1 - cf**2), cf]])
H = np.diag([sqrt(3), 2, sqrt(3)], 1)
H = H + H.T
residuals = {}


def check(label, lhs, rhs, tol=2e-11):
    error = float(np.max(np.abs(np.asarray(lhs) - rhs)))
    residuals[label] = max(residuals.get(label, 0), error)
    if not error <= tol:
        raise AssertionError((label, error, lhs, rhs))


def table(path, columns, rows):
    with open(path, "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(columns.split())
        for row in rows:
            writer.writerow([f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                             for v in row])


def kron(*args):
    val = args[0]
    for part in args[1:]:
        val = np.kron(val, part)
    return val


def adj(M):
    return M.conj().T


def conj(U, M):
    return U @ M @ adj(U)


def comm(M, A):
    return M @ A - A @ M


def norm2(A):
    return np.vdot(A, A).real / len(A)


def hermitian_function(M, func):
    vals, cols = np.linalg.eigh(M)
    assert min(vals) > 0
    return (cols * func(vals)) @ adj(cols)


def exchange(b):
    return kron(P, P) + kron(Q, Q) + b * kron(V, V.T) + np.conj(b) * kron(V.T, V)


XL, XR = kron(X, I), kron(I, X)
C = kron(P, I) + kron(Q, X)
S = exchange(1)
B = (XL + XR) / 2
B8 = kron(I, B)
D0, D1 = kron(X, I4), kron(X, X, X)


def partial(M, dims, keep):
    """Trace away axes, keeping the other tensor factors in original order."""
    ds = list(dims)
    arr = M.reshape(ds + ds)
    for k in reversed(range(len(ds))):
        if k not in keep:
            arr = np.trace(arr, axis1=k, axis2=k + len(ds))
            ds.pop(k)
    n = int(np.prod(ds))
    return arr.reshape(n, n)


def clock(a):
    c, s = np.cosh(a), np.sinh(a)
    d, e = c * (c*c + 2*s*s), -s * (2*c*c + s*s)
    ell = e/d
    return c * np.cosh(2*a), d, ell, np.arctanh(ell)


def path(chi, b):
    """Order L, R, probe 1, probe 2. Finite rotation with equilibrium trace cf."""
    def contact(U):
        return kron((I4 + chi*XL)/2, I4) + kron((I4 - chi*XL)/2, U)
    g1 = contact(kron(turn, I)) @ kron(C, I4)
    g2 = kron(exchange(b), I4)
    g3 = kron(C @ exchange(b), I4) @ contact(kron(I, turn))
    J = np.zeros((64, 64), dtype=complex)
    for j, g in enumerate((g1, g2, g3), start=1):
        F = np.outer(I4[j], I4[j-1])
        link = H[j, j-1] * kron(F, g)
        J += link + adj(link)
    return J, g3 @ g2 @ g1


def check_path():
    states = {}
    for chi, b in product(signs, (*signs, 1j, np.exp(0.3j))):
        J, circuit = path(chi, b)
        check("path spectrum", np.linalg.eigvalsh(J), np.repeat([-3, -1, 1, 3], 16))
        check("circuit unitarity", adj(circuit) @ circuit, np.eye(16))
        # Include a Y tangent and a population imbalance in the input.
        for x in (-0.31, 0.25):
            rho = kron((I + x*X + 0.3*Y - 0.2*Z)/2, I/2, P, P)
            measured = np.trace(conj(circuit, rho) @ kron(I4, Q, Q))
            check("coherent joint readout", measured, (1-cf**2)**2*(1+x*np.real(b))/4)
        for a in (0, -0.25, a0, 1.0):
            K = expm(-a*H)
            z, d, ell, kappa = clock(a)
            raw = expm(-a*J)
            check("partition", np.trace(raw)/64, z)
            h = raw / np.trace(raw)
            if a == a0 and b in signs:
                states[chi, b] = h
            check("clock discarded", partial(h, (4, 16), [1]), np.eye(16)/16)
            ct = partial(h, (4, 16), [0])
            check("clock diagonal", np.diag(ct), np.diag(K)/(4*z))
            cf_term = (1+cf+(1-cf)*chi*b)/2
            check("last link", ct[3, 2], -sqrt(3)*np.sinh(a)*np.cosh(a)**2*cf_term/(16*z))
            mid = partial(h, (4, 4, 4), [0, 1])[4:12, 4:12]
            check("stage mass", np.trace(mid), d/(2*z))
            reg = mid*8/np.trace(mid)
            check("middle density", reg, np.eye(8) + ell*kron(X, exchange(b)))
            t = 0.71
            A = hermitian_function(reg, lambda x: x**(1j*t))
            diff = conj(A, B8) - B8
            predicted = np.sin(kappa*t)**2 * (1-np.real(b))
            check("address discrepancy", norm2(diff), predicted)
            check("perturbed norm", np.trace(reg @ adj(diff) @ diff)/8, predicted)
            check("full unitary", conj(expm(-1j*a*t*J), kron(I4, B, I4)),
                  conj(hermitian_function(h, lambda x: x**(1j*t)), kron(I4, B, I4)))
    return states


def check_records(states):
    rows = []
    dims = (4, 2, 2, 4)
    ref = None
    # Two fair digits. Construct the full states before forgetting either one.
    laws = {"aligned": lambda x, y: 1, "second_digit": lambda x, y: y,
            "reversed": lambda x, y: -1, "whole_twist": lambda x, y: x}
    for x, y in product(signs, repeat=2):
        D = kron(I4, np.diag([1, y]), I, I4)
        check("hidden automorphism", conj(D, states[x*y, 1]), states[x, y])
    for name, law in laws.items():
        branches = [(x, law(x, y)) for x, y in product(signs, repeat=2)]
        v, w = sum(b for _, b in branches)/4, sum(x*b for x, b in branches)/4
        h = sum(states[x, b] for x, b in branches)/4
        diagonal = sum(conj(kron(I4, p, I, I4), h) for p in (P, Q))
        if ref is None:
            ref = diagonal
        dist = np.linalg.norm(diagonal-ref, "fro")
        if w == 0:
            check("all L-diagonal data", diagonal, ref)
        else:
            assert dist > 0.01
        ct = partial(h, dims, [0])[2:, 2:]
        vals = np.linalg.eigvalsh(ct/np.trace(ct))
        gap = vals[1]-vals[0]
        K = expm(-a0*H)
        predicted = np.hypot(K[2, 2]-K[3, 3], K[3, 2]*(1+cf+(1-cf)*w)/4)
        check("clock spectral gap", gap, predicted/(K[2, 2]+K[3, 3]))
        mid = partial(h, dims, [0, 1, 2])[4:12, 4:12]
        witness = np.trace(mid @ D1)/np.trace(mid @ D0)
        check("unconditioned witness", witness, v)
        rows.append([name, v, w, gap, np.log(vals[1]/vals[0]), witness.real or 0.0, dist])
    table("routes.csv", "law v w0 clock_gap frequency witness diagonal_frobenius", rows)


def check_middle():
    _, _, ell, kappa = clock(a0)
    tstar = pi/(2*abs(kappa))
    rows = []
    for m in [*np.linspace(-1, 1, 201), 1j, np.exp(-0.2j), 0.4+0.3j, -0.2j]:
        T = exchange(m)
        h = np.eye(8) + ell*kron(X, T)
        logh = hermitian_function(h, np.log)
        speed = sqrt(norm2(comm(logh, B8)))
        scale = abs(ell)*abs(1-m)/sqrt(2)
        assert scale/(1+abs(ell))-1e-12 <= speed <= scale/(1-abs(ell))+1e-12
        check("density commutator", norm2(comm(h, B8)), scale**2)
        check("readout ratio", np.trace(h @ D1)/np.trace(h @ D0), np.real(m))
        dim = 16 - np.linalg.matrix_rank(kron(T, I4)-kron(I4, T.T), tol=1e-10)
        assert dim == (10 if np.isclose(abs(m), 1) else 8 if m == 0 else 6)
        if np.iscomplexobj(m):
            continue
        for t in (0, tstar/3, tstar, 2*tstar):
            observed = norm2(conj(expm(1j*t*logh), B8)-B8)
            predicted = sum(np.sin(t/2*np.log((1+s*ell)/(1+s*ell*m)))**2 for s in signs)
            check("reduced curve", observed, predicted)
            # Average the discrepancies only after separately flowing each fibre.
            before = 0
            for b in signs:
                U = expm(1j*t*kappa*kron(X, exchange(b)))
                before += (1+b*m)/2 * norm2(conj(U, B8)-B8)
            check("resolved curve", before, np.sin(kappa*t)**2*(1-m))
            if t == tstar:
                rows.append([m, 1-m, observed, speed, dim])
    assert all(r[2] > s[2] for r, s in zip(rows, rows[1:]))
    table("visibility.csv", "v resolved_sq reduced_sq initial_speed fixed_dimension", rows)
    scales = []
    for a in (0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 0.8, 1, 1.5):
        z, d, ell, kappa = clock(a)
        m0 = d*ell/(4*z)
        check("calibration", m0, expm(-a*H)[2, 1]/(4*z))
        scales.append([a, ell, kappa, pi/(2*abs(kappa)), d/(2*z), m0])
    table("calibration.csv", "a ell kappa optimal_time middle_mass whole_mean_M0", scales)


def check_overlap():
    def E_A(M):
        return kron(partial(M, (2, 4, 2), [0, 1])/2, I)

    def E_B(M):
        blocks = partial(M, (2, 4, 2), [1, 2])/2
        y = (blocks[::2, ::2]+conj(S, blocks[1::2, 1::2]))/2
        return kron(I, y, P)+kron(I, conj(S, y), Q)

    def E_O(M):
        y = partial(M, (2, 4, 2), [1])/4
        return kron(I, (y+conj(S, y))/2, I)

    # Test every matrix unit in the ambient factor of page 10.
    columns = []
    for M in np.eye(256).reshape(256, 16, 16):
        E = E_O(M)
        check("projection AB", E_A(E_B(M)), E)
        check("projection BA", E_B(E_A(M)), E)
        columns.append(E.ravel())
    assert np.linalg.matrix_rank(np.stack(columns), tol=1e-10) == 10
    ell = clock(a0)[2]
    for b in (1, -1, 0, 1j, 0.5-0.1j):
        h = np.eye(16)+ell*kron(X, exchange(b), I)
        check("trace on second factor", E_B(h), np.eye(16))
        check("trace on intersection", E_O(h), np.eye(16))
        largest = max(norm2(comm(h, x.reshape(16, 16))) for x in columns)
        assert (largest < 1e-20) == (b == 1)
    # A pair of overlapping two-cell regions embedded in three full cells.
    # Use a product reference trace with a faithful perturbation on each private cell.
    for b in signs:
        local = (np.eye(8)+ell*kron(X, exchange(b)))/8
        private = np.diag([0.4, 0.6])
        phase = hermitian_function(private, lambda x: x**(0.31j))
        for Y1 in (B8, kron(Z, XL), kron(X, Z, Z)):
            u = hermitian_function(local, lambda x: x**(0.31j))
            full = kron(I, Y1, I)
            left, right = kron(phase, u, I), kron(I, u, phase)
            check("complete cell action", conj(left, full), conj(right, full))
        check("ordered positions", conj(exchange(b), kron(Z, I)), kron(I, Z))
        check("shared clock", comm(exchange(b), S), np.zeros((4, 4)))
    assert norm2(comm(C, B)) > 0.4


def check_loops():
    points = list(product(signs, repeat=2))
    rows = []
    for values in product(signs, repeat=4):
        f = dict(zip(points, values))
        errors = [(f[x, y]*f[y, z]-f[x, z])**2 for x, y, z in product(signs, repeat=3)]
        defect = sum(errors)/len(errors)
        v = sum(values)/4
        receiver = all(f[x, -1] == f[x, 1] for x in signs)
        approx = min(sum((f[x, y]-f[x, z]*f[y, z])**2 for x, y in points)/4 for z in signs)
        assert approx <= defect
        if receiver:
            check("receiving law", defect/2, 1-v)
        if defect == 0:
            check("flat law", v, ((f[1, 1]+f[-1, 1])/2)**2)
        rows.append([*values, int(receiver), v, defect/4, approx])
    assert sorted(r[5] for r in rows if r[6] == 0) == [0, 1]
    table("triangles.csv", "b_mm b_mp b_pm b_pp receiver_only v failure best_anchor_sq", rows)

    # Check the shared sum against all three edge operators on three labels.
    axes = (1, 1j, np.exp(0.37j))
    total = np.zeros((8, 8), complex)
    for i, u in enumerate(axes):
        parts = [I]*3
        parts[i] = u*V + np.conj(u)*V.T
        total += kron(*parts)
    for i, j in ((0, 1), (1, 2), (0, 2)):
        order = [i, j, 3-i-j]
        perm = np.eye(8).reshape(2, 2, 2, 8).transpose(*order, 3).reshape(8, 8)
        for s in signs:
            link = kron(exchange(s*axes[i]*np.conj(axes[j])), I)
            branch = conj(perm.T, link)
            check("three-label shared sum", norm2(comm(branch, total)), 4*(1-s))
    # A square with independent sign per signal vertex, two spare vertices.
    for x, y in product(signs, repeat=2):
        assert x*y*y*x == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run Python with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="also generate the vector figure")
    args = parser.parse_args()
    check_records(check_path())
    check_middle()
    check_overlap()
    check_loops()
    print("PASS. Four-stage matrix dimension 64, 32 equilibrium paths, 16 sign tables.")
    print("Both trace projections tested on all 256 matrix units. Intersection dimension 10.")
    print("201 real mixtures and 4 complex first moments. Two exactly consistent binary tables.")
    print(f"All {len(residuals)} numerical checks had maximum entrywise residual below 2e-11.")
    for label in sorted(residuals):
        print("PASS", label)
    if args.plot:
        from figures import draw
        draw()
