"""Reproducible finite checks for arithmetic inclusions and the exchange clock.

Only Python, NumPy and SciPy are needed unless --plot is requested.
The partitions of four positions in the tables list their cells separated by a vertical bar.
"""
import argparse
import csv
from itertools import product
from math import exp, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise SystemExit("Please run with Python assertions enabled.")

I = np.eye(2)
I4 = np.eye(4)
X = I[::-1]
P, Q = np.diag([1, 0]), np.diag([0, 1])
Z = P-Q
V = np.array([[0, 0], [1, 0]])
Y = 1j*(V-V.T)
signs = (-1, 1)
addresses = list(product(signs, repeat=2))
reverse = np.eye(4)[[0, 2, 1, 3]]
a = 0.4
c = 4/7
ap, dp = (1+c)/2, (1-c)/2
tol = 3e-10
residuals = {}


def check(name, lhs, rhs, atol=tol):
    err = float(np.max(np.abs(np.asarray(lhs)-rhs)))
    assert err < atol, (name, err, lhs, rhs)
    residuals[name] = max(residuals.get(name, 0), err)


def table(filename, headers, rows):
    with open(filename, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(headers.split())
        for row in rows:
            w.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x
                        for x in row])


def kron(*args):
    acc = args[0]
    for x in args[1:]:
        acc = np.kron(acc, x)
    return acc


def adj(U):
    return U.conj().T


def conj(U, A):
    return U @ A @ adj(U)


def comm(U, A):
    return U @ A - A @ U


def exchange(z):
    return kron(P, P)+kron(Q, Q)+z*kron(V, V.T)+np.conj(z)*kron(V.T, V)


XL, XR = kron(X, I), kron(I, X)
S = exchange(1)
B = (XL + XR)/2
C = kron(P, I)+kron(Q, X)
P00 = kron(P, P)
H = np.diag([sqrt(3), 2, sqrt(3)], 1)
H = H + H.T
K = expm(-a*H)
partition = np.trace(K)/4


def partitions(n):
    if n == 0:
        yield ()
        return
    for cells in partitions(n-1):
        yield cells + ((n-1,),)
        for i, cell in enumerate(cells):
            yield cells[:i] + (cell+(n-1,),) + cells[i+1:]


def name(cells):
    return "|".join("".join(map(str, x)) for x in cells)


def membership(cells):
    return np.array([[float(i in cell) for i in range(4)] for cell in cells])


parts = {name(p): p for p in partitions(4)}
masks = {k: membership(z).T @ membership(z) for k, z in parts.items()}
diag, middle, end = "0|1|2|3", "0|12|3", "03|1|2"
assert len(parts) == 15
links = list(zip(*np.tril_indices(4, -1)))


def check_clocks():
    counts = kron(Q, I)+kron(I, Q)
    theta = 2*pi/3
    rotations = [expm(-1j*k*theta*counts) for k in range(3)]
    units = np.eye(16).reshape(-1, 4, 4)
    for M in units:
        sym = (M+conj(S, M))/2
        twirl = sum(conj(R, M) for R in rotations)/3
        check("three rotation average", twirl, M*masks[middle])
        if np.array_equal(M, np.diag(M.diagonal())):
            check("symmetric count", comm(twirl, counts), 0)
            check("symmetric position", comm(sym, S), 0)
    check("Choi rank", np.linalg.matrix_rank(
        sum(np.outer(R.ravel(), R.ravel().conj()) for R in rotations)/3), 3)
    check("replica expectation", (XL+conj(S, XL))/2, B)
    # Commutants of all conjugate swaps, and of symmetric positions.
    syms = [(np.diag(x)+conj(S, np.diag(x)))/2 for x in I4]
    for ops, target in [([S], 10), (syms, 6), ([exchange(z) for z in (1, -1, 1j)], 5)]:
        test = np.stack([[comm(A, M).ravel() for M in units] for A in ops])
        assert 16-np.linalg.matrix_rank(test.transpose(0, 2, 1).reshape(-1, 16)) == target
    check("mixed clock distance", np.linalg.norm(B, "fro")/2, 1/sqrt(2))
    rows = []
    for j in range(301):
        time = j/5
        d = log(9/8)
        r = np.sinc(d*time/pi)
        # Independent quadrature on the finite interval.
        if j % 10 == 0:
            u, w = np.polynomial.legendre.leggauss(32)
            check("finite time coefficient", np.dot(w, np.cos(d*time*u))/2, r)
        assert 1-r <= (d*time)**2/6 + tol
        rows.append([time, 1, r, np.sinc(log(2)*time/pi)])
    table("synchrony.csv", "time equal_frequencies mixed_frequencies unwanted", rows)


def graph_types(cells):
    owner = {k: i for i, cell in enumerate(cells) for k in cell}
    neighbors = [set() for _ in cells]
    for i, (x, y) in enumerate(addresses):
        neighbors[owner[i]].add(owner[addresses.index((y, x))])
    seen = {}
    odd, bip = 0, 0
    for start in range(len(cells)):
        if start in seen:
            continue
        seen[start] = 1
        pending = [start]
        conflict = False
        while pending:
            i = pending.pop()
            for j in neighbors[i]:
                if j not in seen:
                    seen[j] = -seen[i]
                    pending.append(j)
                elif seen[j] == seen[i]:
                    conflict = True
        odd += int(conflict)
        bip += int(not conflict)
    return odd, bip


def intersections():
    # Find the common matrix functions independently of the graph criterion.
    gamma = kron(reverse, S, S)
    ident = np.eye(64)
    E2 = (ident + gamma)/2
    rows, records = [], {}
    for label, cells in parts.items():
        R = membership(cells)
        average = R.T @ np.diag(1/R.sum(axis=1)) @ R
        E1 = kron(average, np.eye(16))
        singular, vec = np.linalg.eigh(2*ident-E1-E2)
        common = vec[:, singular < 1e-9].T.reshape(-1, 4, 4, 4)
        odd, bip = graph_types(cells)
        assert len(common) == 10*odd+16*bip
        local_dims = [np.linalg.matrix_rank(common[:, i].reshape(len(common), 16),
                                            tol=1e-9) for i in range(4)]
        ordered = 16 in local_dims
        assert ordered == bool(bip)
        defect = np.linalg.norm(comm(E1, E2), ord=2)
        assert (defect < tol) == (np.max(abs(comm(average, reverse))) < tol)
        if label == "01|23":
            check("first address projection commutator", defect, 0.5)
        rows.append([label, odd, bip, len(common), int(ordered), int(defect < tol),
                     0 if defect < tol else defect])
        records[label] = (average, common, ordered)
    table("addresses.csv", "cells odd bipartite dimension ordered commuting defect", rows)
    return records


def sector_path(chi, b, f1, f2):
    """A pair of independent reflection probes, in their two spectral sectors."""
    W1 = I4 if f1 == 1 else chi*XL
    W2 = I4 if f2 == 1 else chi*XL
    U = exchange(b)
    gates = (W1 @ C, U, C @ U @ W2)
    J = np.zeros((16, 16), complex)
    for i, gate in enumerate(gates, 1):
        link = H[i, i-1]*kron(np.outer(I4[i], I4[i-1]), gate)
        J += link + adj(link)
    d = expm(-a*J)/partition
    check("reference normalization", np.trace(d), 16)
    check("density after forgetting all timing", sum(
        d[4*j:4*j+4, 4*j:4*j+4] for j in range(4))/4, I4)
    return d


def readout_check():
    # Prepare |+> on each probe, apply a controlled Z, read out |- >.
    # The idle and active means are zero and one, respectively.
    plus, minus = (I+X)/2, (I-X)/2
    for chi, b in product(signs, (1, -1, 1j, np.exp(0.37j))):
        def W(probe):
            return kron((I4+chi*XL)/2, I4)+kron((I4-chi*XL)/2, probe)
        U = exchange(b)
        circuit = (kron(C @ U, I4) @ W(kron(I, Z)) @ kron(U, I4)
                   @ W(kron(Z, I)) @ kron(C, I4))
        for r in (0, 0.15, 0.5, 1):
            for x in (-0.41, 0.21):
                signal = (I+x*X+0.22*Y-0.1*Z)/2
                rho = kron(signal, r*P+(1-r)*Q, plus, plus)
                actual = np.trace(conj(circuit, rho) @ kron(I4, minus, minus))
                if b in signs or r == 0.5:
                    check("coherent probe readout", actual, (1+x*np.real(b))/4)
    rho = (I+0.3*X-0.25*Y+0.42*Z)/2
    check("Pauli reset", sum(conj(U, rho) for U in (I, X, Y, Z))/4, I/2)


def retained_checks(paths):
    for (chi, b), ds in paths.items():
        passed, single = [], []
        for label, mask in masks.items():
            block = ds*kron(mask, np.ones((4, 4)))
            if all(np.max(abs(comm(block, kron(I4, Y1)))) < tol for Y1 in (S, B)):
                passed.append(label)
            if np.max(abs(comm(block, kron(I4, B)))) < tol:
                single.append(label)
        assert set(passed) == ({diag, middle} if b == 1 else {diag}), (chi, b, passed)
        if b in signs:
            assert end in single
        else:
            assert end not in single
    # Conditional on one address, compare the entire coherent link at fixed t.
    ell = K[2, 1]/K[1, 1]
    kappa = np.arctanh(ell)
    for (chi, b), ds in paths.items():
        d = ds[0, 4:12, 4:12]
        vals, u = np.linalg.eigh(d)
        for t in (0.46, pi/(2*abs(kappa))):
            motion = (u*vals**(1j*t)) @ adj(u)
            O = kron(I, B)
            delta = conj(motion, O)-O
            check("middle discrepancy", np.linalg.norm(delta)**2/8,
                  np.sin(kappa*t)**2*(1-b.real))


def exhaustive(records, paths):
    """All 15*15*16 covers and laws. Retain both probes and test a basis of every intersection."""
    rows = []
    tested = passes = live = 0
    for rule in product(signs, repeat=4):
        laws = "".join("+" if x == 1 else "-" for x in rule)
        raw = np.stack([paths[x, b] for (x, _), b in zip(addresses, rule)])
        for cell, (average, basis, ordered) in records.items():
            # Project onto the timed address observations, keeping the probes.
            d = np.einsum("xy,yfij->xfij", average, raw)
            delta, moving = {}, {}
            for i, j in links:
                R = d[:, :, 4*i:4*i+4, 4*j:4*j+4]
                # basis is a list of functions on ordered pairs with M4 values.
                largest = np.max(abs(comm(R[None], basis[:, :, None])))
                delta[i, j] = largest
                scalar = np.trace(R, axis1=-2, axis2=-1)[:, :, None, None]*I4/4
                moving[i, j] = np.max(abs(R-scalar)) > tol
            for clock, mask in masks.items():
                tested += 1
                retained = [pair for pair in links if mask[pair]]
                error = max([delta[p] for p in retained], default=0)
                ok = error < tol
                active = any(moving[p] for p in retained)
                if ok:
                    passes += 1
                    live += int(active)
                    rows.append([cell, clock, laws, len(basis), int(active)])
                # Independent prediction from the visible moments and graph.
                chi = np.array([x for x, _ in addresses])
                zero = all(np.max(abs(average @ f)) < tol for f in
                           (chi, np.array(rule), chi*rule))
                predicted = (clock == diag or
                             (clock == middle and min(rule) == 1 and not ordered)
                             or (clock == end and zero))
                assert ok == predicted, (cell, clock, rule, ok, predicted)
                if ok:
                    assert active == (clock == middle)
    assert (tested, passes, live) == (3600, 257, 13)
    table("compatible.csv", "address_cells clock_cells rule dimension moves_labels", rows)
    return tested, passes, live


def temperature_check(paths):
    # Faithful equilibrium probabilities for the signs of each probe turn.
    prob = {1: ap, -1: dp}
    weights = np.array([prob[x]*prob[y] for x, y in addresses])
    rows, guarantees = [], []
    laws = {
        "aligned": (1, 1, 1, 1),
        "whole_twist": (-1, -1, 1, 1),
        "reversed": (-1, -1, -1, -1),
        "independent": (-1, 1, -1, 1),
        "imaginary": (1j,)*4,
        "quarter_turn": (1j, 1, 1j, 1),
        "complex": (np.exp(0.37j), 1j, -1, 1),
    }
    for which, rule in laws.items():
        raw = np.stack([paths[x, b] for (x, _), b in zip(addresses, rule)])
        mx = np.mean(rule)
        w = np.mean([x*b for (x, _), b in zip(addresses, rule)])
        state = np.einsum("f,fij->ij", weights, raw.mean(axis=0))

        def link(i, j):
            return state[4*i:4*i+4, 4*j:4*j+4]*partition/K[i, j]

        for i, j in ((1, 0), (2, 0), (3, 1)):
            check("forbidden link", comm(link(i, j), S)[3, 1], ap)
        check("last link", comm(link(3, 2), S)[1, 3], -ap)
        check("middle moment", link(2, 1), exchange(mx))
        check("endpoint witness", link(3, 0)[1:3, 0],
              np.array([ap*dp*np.conj(w), dp**2*np.conj(mx)]))
        r = {pair: ap for pair in links}
        r[2, 1] = abs(1-mx)/sqrt(2)
        r[3, 0] = dp*sqrt(ap**2*abs(w)**2+dp**2*abs(mx)**2)
        accepted = []
        for clock, mask in masks.items():
            d = state*kron(mask, np.ones((4, 4)))
            e, v = np.linalg.eigh(d)
            assert e.min() > 0
            logarithm = (v*np.log(e)) @ adj(v)
            g = max(np.linalg.norm(comm(logarithm, kron(I4, O)))/4 for O in (B, S, P00))
            bound = max((abs(K[pair])*r[pair] for pair in links if mask[pair]), default=0)
            bound /= 2*sqrt(2)*exp(3*abs(a))
            assert g+tol >= bound
            if g < tol:
                accepted.append(clock)
            rows.append([which, clock, 0 if g < tol else g, bound, int(g < tol)])
        desired = {diag}
        if abs(mx-1) < tol:
            desired.add(middle)
        if abs(mx)+abs(w) < tol:
            desired.add(end)
        assert set(accepted) == desired
    for i, j in links:
        coeff = abs(K[i, j])/(2*sqrt(2)*exp(3*abs(a)))
        floor = dp**2 if (i, j) == (3, 0) else (0 if (i, j) == (2, 1) else ap)
        guarantees.append([str(i)+str(j), coeff, floor, floor*coeff])
    table("speeds.csv", "law clock_cells g lower_bound passes", rows)
    table("bounds.csv", "link coefficient witness_floor speed_floor", guarantees)



def sector_measurement():
    # Generate the algebra of the two sector projections and the four positions.
    plus, minus = (I4+S)/2, (I4-S)/2
    tests = [np.diag(x) for x in I4]
    span = tests + [p @ minus @ q for p in tests for q in tests]
    assert np.linalg.matrix_rank(np.stack(span).reshape(-1, 16)) == 6
    assert all(np.array_equal(m*masks[middle], m) for m in span)
    check("balanced product", tests[2] @ S @ tests[1], kron(V, V.T))
    rows = []

    def entropy(h):
        eigen = np.linalg.eigvalsh(h)
        return np.dot(eigen, np.log(eigen))/4

    for cut, mask in masks.items():
        trace_distance = np.abs(np.linalg.eigvalsh((plus/3-minus)*mask)).sum()/2
        keep = bool(mask[1, 2])
        check("sector distance", trace_distance, 1 if keep else 2/3)
        check("tracial timing data", I4*mask, I4)
        for theta in (-1.0, 0.0, 0.1, 0.4, 1.0):
            normalizer = (3*exp(theta)+exp(-theta))/4
            r, s = exp(theta)/normalizer, exp(-theta)/normalizer
            loss = (r*log(r)+s*log(s)-(r+s)*log((r+s)/2))/4
            h = expm(theta*S)/normalizer
            delta = entropy(h)-entropy(h*mask)
            check("sector entropy loss", delta, 0 if keep else loss)
            rows.append([cut, theta, int(keep), trace_distance, (1+trace_distance)/2,
                         0 if abs(delta) < tol else delta])
    table("sectors.csv", "clock_cells theta middle_kept distance success entropy_loss", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="render the vector figure")
    args = parser.parse_args()
    check_clocks()
    sector_measurement()
    readout_check()
    records = intersections()
    phases = (1, -1, 1j, np.exp(0.37j))
    paths = {(chi, b): np.array([sector_path(chi, b, x, y) for x, y in addresses])
             for chi, b in product(signs, phases)}
    retained_checks(paths)
    tested, passed, live = exhaustive(records, paths)
    temperature_check(paths)
    print("All checks passed with assertions enabled.")
    print("15 clock partitions, 15 address partitions and 16 deterministic sign laws.")
    print(f"{tested} cases, {passed} compatible, {live} compatible with label motion.")
    print("7 hidden laws tested at all 15 clock cuts after tracing thermal probes.")
    print("All numerical identities below absolute tolerance 3e-10.")
    for test in sorted(residuals):
        print("PASS", test)
    if args.plot:
        from figures import draw
        draw()
