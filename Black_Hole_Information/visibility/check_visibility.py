"""Finite audits of the three computations in BHI-14. Run without -O."""

from itertools import combinations, product
from math import comb, sqrt
from pathlib import Path
import subprocess, sys

import numpy as np
from numpy.testing import assert_allclose
import visibility as v

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(1414)


def close(x, y):
    assert_allclose(x, y, atol=2e-9, rtol=1e-8)


def phase_test():
    for q in (5, 7, 9, 11):
        x, omega, S, P, gap, pair = v.data(q)
        k = q // 2
        close(P.sum(axis=1), 1)
        assert gap >= pair >= v.GAP
        same = P[0, x[:, k] != x[:, k + 1]].sum()
        assert same <= 2 * pair + 1e-10
        for a in range(1, k + 1):
            f = np.prod(x[:, 0 : 2 * a : 2] - x[:, 1 : 2 * a : 2], axis=1)
            ev = (f @ (P @ f)) / (f @ f)
            close(P @ f, f * ev)
            assert abs(ev) <= 1 - pair + 1e-10
        if q > 9:
            continue
        d = len(x)
        for _ in range(5):
            phases = np.exp(1j * rng.normal(size=(d, 3)))
            F = phases * np.sqrt([0.2, 0.3, 0.5])
            out = omega * (F @ F.conj().T)
            gain = v.entropy(np.linalg.eigvalsh(out)) - S
            rho = F.conj().T @ F / d
            loss = 1 - np.trace(rho @ rho).real
            assert gain >= gap * loss - 1e-10
            # Perturb the diagonal unitaries by small dense orthogonal rotations.
            u = np.linalg.qr(rng.normal(size=(d, 2)))[0]
            z = 0.31
            A = np.array([[np.cos(z) - 1, -np.sin(z)], [np.sin(z), np.cos(z) - 1]])
            R = np.eye(d) + u @ A @ u.T
            T = R @ out @ R.T
            D = R.diagonal()[:, None] * F
            N = [(R - np.diag(R.diagonal())) * f[None, :] for f in F.T]
            eta = 1 - np.linalg.norm(D) ** 2 / d
            leak = sum(np.trace(M @ omega @ M.conj().T).real for M in N)
            assert leak <= eta + 2 * sqrt(eta * (d - 1))
            close(gain, v.entropy(np.linalg.eigvalsh(T)) - S)
            defect = 1 - np.linalg.eigvalsh(D.conj().T @ D / d)[-1]
            bound = (
                eta
                + (sqrt(eta) + (sqrt(gain) + sqrt(8 * (eta + leak))) / sqrt(gap)) ** 2
            )
            assert defect <= bound
    print(
        "Radial kernel, individual modes, phase ensembles and off-diagonal perturbations passed."
    )


def distant_signs():
    """Compare matching tests to the exact slice and audit the dominant-sign bound."""
    for q in (5, 7, 9):
        x, omega, S, *_ = v.data(q)
        k = q // 2
        # Conditional product law for the X measurements at a fixed matching.
        # Each pair has outcomes 00, 11, symmetric and antisymmetric.
        # The last position contributes one extra fair bit.
        pair_basis = np.array(
            [
                [1.0, 0, 0, 0],
                [0, 0, 0, 1],
                [0, 1 / sqrt(2), 1 / sqrt(2), 0],
                [0, 1 / sqrt(2), -1 / sqrt(2), 0],
            ]
        )
        ids = x @ 2 ** np.arange(q - 1, -1, -1)
        Q = np.eye(2)
        for _ in range(k):
            Q = np.kron(pair_basis, Q)
        Q = Q[:, ids]
        indices = np.array(list(product(*([range(4)] * k + [range(2)]))))
        weight = np.array([0, 2, 1, 1])[indices[:, :k]].sum(axis=1) + indices[:, k]
        score = np.array([0, 0, 1, -1])[indices[:, :k]].sum(axis=1)
        keep = weight == k
        Q = Q[keep]
        close(Q.T @ Q, np.eye(len(x)))
        # A size-j mask on a random matching is distributed like a uniformly
        # placed j-subset on this fixed matching.
        prob = []
        for j in range(k + 1):
            sets = list(combinations(range(q), j))
            cuts = []
            event = 0
            for mask in sets:
                sign = np.ones(q)
                sign[list(mask)] = -1
                crosses = sign[: 2 * k : 2] * sign[1 : 2 * k : 2]
                cuts.append((crosses < 0).sum())
                law = np.full(len(indices), 0.5)
                for i, s in enumerate(crosses):
                    m = s * v.GAMMA**2
                    law *= np.array([1, 1, 1 + m, 1 - m])[indices[:, i]] / 4
                close(law @ score, v.GAMMA**2 / 2 * sum(crosses))
                close(law[keep].sum(), comb(q, k) / 2**q)
                conditional = law[keep] / law[keep].sum()
                f = np.prod(1 - 2 * x[:, list(mask)], axis=1)
                true = Q * f
                close(np.sum((true @ omega) * true, axis=1), conditional)
                event += conditional[score[keep] < 0].sum()
            close(np.mean(cuts), j * (q - j) / q)
            assert np.var(cuts) <= 4 * q
            prob.append(event / len(sets))
        # Use a nonidentity dominant mask. The entropy and return checks
        # independently compare direct matrix and two-draw formulas.
        masks = [{0, 1}, set(range(k, q - 1))] + [{i} for i in range(q)]
        b0, b1 = 0.5 / (q + 1), 0.6 / q
        weights = np.array([1 - b0 - b1, b0] + [b1 / q] * q)
        Z = np.array([np.prod(1 - 2 * x[:, list(s)], axis=1) for s in masks])
        out = omega * ((Z.T * weights) @ Z)
        gain = v.entropy(np.linalg.eigvalsh(out)) - S
        dist = np.array([[len(a ^ b) for b in masks] for a in masks])
        u = 4 * dist * (q - dist) / (q * (q - 1))
        factors = []
        for i, j in combinations(range(q), 2):
            factors.append(weights @ [(-1) ** len({i, j} & a) for a in masks])
        close(1 - np.mean(np.square(factors)), weights @ u @ weights)
        bound = v.entropy(np.array([b0, 1 - b0])) + 3 * b1 * np.log(
            (1 + v.GAMMA) / (1 - v.GAMMA)
        )
        p = np.array(prob)[np.minimum(dist[0], q - dist[0])]
        avg = weights @ p
        info = weights @ (p * np.log(p / avg) + (1 - p) * np.log((1 - p) / (1 - avg)))
        assert -1e-10 <= info <= gain + 1e-10 <= bound + 2e-10
    print(
        "Random matchings, conditioned exchange distributions and dominant signs passed."
    )


def protected():
    for q in [7, 9]:
        x, omega, S, *_ = v.data(q)
        k = q // 2
        d = len(x)
        basis = np.linalg.qr(x)[0]
        Z = 1 - 2 * x[:, 0]
        D = np.diag(x[:, 0])
        A = D @ basis
        B = A @ np.linalg.pinv(A)
        U = np.eye(d) - 2 * (D - B)
        close(U @ U, np.eye(d))
        close(U @ basis, basis)
        # The diagonal lies in the same two-dimensional span after protection.
        close(
            U.diagonal(),
            np.where(
                x[:, 0],
                -1 + 2 * np.linalg.matrix_rank(B, tol=1e-8) / comb(q - 1, k - 1),
                1,
            ),
        )
        out = 0.8 * omega + 0.2 * U @ omega @ U.T
        assert v.entropy(np.linalg.eigvalsh(out)) >= S - 1e-10
        assert np.linalg.norm(U - np.diag(Z)) ** 2 / d <= 4 * q / d + 1e-9
    print("Protected singleton involutions, fixed subspaces and diagonal spans passed.")


def swaps():
    total = 0
    for q in [7, 9, 11]:
        k = q // 2
        x = v.data(q)[0]
        d = len(x)
        sites = [frozenset(a) for j in range(k + 1) for a in combinations(range(q), j)]
        Z = np.array([np.prod(1 - 2 * x[:, list(s)], axis=1) for s in sites]).T / sqrt(
            d
        )

        def move(S, a, b):
            return S ^ {a, b} if (a in S) != (b in S) else S

        def indices(F):
            return [sites.index(s) for s in F]

        masks = [sites[0], sites[1], sites[2], sites[3], frozenset(range(k))]
        m = len(masks)
        W = Z[:, indices(masks)]
        close(np.abs(W.T @ W - np.eye(m)).max(), 1 / q)
        weights = np.array([0.7, 0.1, 0.08, 0.07, 0.05])
        F = W * np.sqrt(weights)
        rho = F.T @ F
        l = 1 - np.linalg.eigvalsh(rho)[-1]
        cross = 0
        for a, b in combinations(range(q), 2):
            perm = [move(S, a, b) for S in masks]
            Y = Z[:, indices(perm)]
            diff = weights.copy()
            alpha = 0
            for i, S in enumerate(perm):
                if S == masks[i]:
                    diff[i] = 0
                else:
                    alpha += weights[i]
                    if S in masks:
                        diff[i] -= min(weights[i], weights[masks.index(S)])
            D = (W * weights) @ W.T - (Y * weights) @ Y.T
            if q <= 9:
                dist = abs(np.linalg.eigvalsh(D)).sum() / 2
            else:
                _, R = np.linalg.qr(np.hstack([F, Y * np.sqrt(weights)]))
                dist = (
                    abs(
                        np.linalg.eigvalsh((R * np.r_[np.ones(m), -np.ones(m)]) @ R.T)
                    ).sum()
                    / 2
                )
            assert dist + 1e-10 >= diff.sum() * (1 - 2 * m / q**2)
            cross += alpha - diff.sum()
            g = np.sum(F**2) - np.sum(F * (Y * np.sqrt(weights)))
            assert dist >= g - 2 / q - 5 * l - 1e-9
            total += 1
        assert cross <= 2 * (m - 1) * (1 - max(weights)) + 1e-10
        # A nondiagonal positive coefficient matrix in the sign basis.
        C = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
        C = C @ C.conj().T
        for a, b in combinations(range(q), 2):
            images = [move(S, a, b) for S in masks]
            M = [i for i in range(m) if masks[i] != images[i]]
            if not M or any(images[i] in masks for i in M):
                continue
            Y = Z[:, indices(images)]
            mass = np.trace(W[:, M] @ C[np.ix_(M, M)] @ W[:, M].T).real
            _, R = np.linalg.qr(np.hstack([W, Y]))
            D = R[:, :m] @ C @ R[:, :m].T - R[:, m:] @ C @ R[:, m:].T
            dist = abs(np.linalg.eigvalsh(D)).sum() / 2
            assert dist + 1e-9 >= mass - 4 * m * np.trace(C[np.ix_(M, M)]).real / q**2
    print(
        total,
        "transpositions, collision budgets and coherent projection bounds passed.",
    )


def shatter():
    for n in range(1, 5):
        domain = range(2**n)
        cuts = list(domain)
        for f in range(1, 2 ** (2**n)):
            fam = [x for x in domain if (f >> x) & 1]
            R = max(len({(x & s).bit_count() for x in fam}) for s in cuts)
            assert len(fam) <= sum(comb(n, j) for j in range(R))
    print(
        "All 65535 nonempty four-coordinate families and all smaller families passed."
    )


def indexed():
    tested = 0
    for size in (2, 3, 4, 5, 7, 9):
        n, calls, p1 = v.block([0] * size)
        I = np.eye(n + 1)
        s = np.r_[0, np.ones(n) / sqrt(n)]
        u = I[0] - s
        W = I - np.outer(u, u)
        reflection = 2 * np.outer(s, s) - I + 2 * np.outer(I[0], I[0])
        close(W @ W, I)
        close(W @ I[0], s)
        rows = []
        for pattern in product((0, 1), repeat=size):
            mask = np.r_[0, pattern, np.zeros(n - size)]
            Q = reflection @ np.diag(1 - 2 * mask)
            U = W @ np.linalg.matrix_power(Q, calls - 1) @ W
            close(U.T @ U, I)
            prob = mask @ (U[:, 0] ** 2)
            if sum(pattern) == 0:
                close(U[:, 0], I[0])
            if sum(pattern) == 1:
                close(prob, p1)
            # Interpolate on the actual and padded positions, all input addresses.
            for i, j in product(range(n + 1), repeat=2):
                key = (i, j, int(mask[i]), int(mask[j]), int(mask.sum()))
                rows.append((key, U[i, j]))
            tested += 1
        lookup = {}
        for key, u in rows:
            if key in lookup:
                assert abs(lookup[key] - u) < 1e-8
            else:
                lookup[key] = u
    for j in range(1, 7):
        row = v.access(j)
        assert 0 < row["one_floor"] <= row["on_strip"] <= 1
        assert 0 < row["bin_floor"] <= row["on_strip"]
    print(
        tested,
        "rational indexed search patterns, inverses, one-hit rates and address symmetries passed.",
    )


def nested():
    for j in range(1, 8):
        a = v.regular(j)
        b = v.prefix.plan(2 ** a["log2_n"], g=a["g"])
        assert a["neutral"] == b["neutral"] and a["levels"] == b["levels"]
        assert a["stride"] >= 1 and a["visits_per_site_floor"] >= a["windows"] / 2
    # Sum missing-site constraints backwards at staggered deadlines.
    # With computational permutations there may be previous witnesses in the controls.
    for n in range(4, 12, 2):
        d = 2**n
        for _ in range(20):
            states = np.array(list(product((0, 1), repeat=n)), dtype=int)
            keep = np.ones(d, dtype=bool)
            for j in range(n // 2):
                allowed = [i for i in range(n) if i % 2 or i < 2 * j]
                if len(allowed) >= 3:
                    a, b, c = rng.choice(allowed, size=3, replace=False)
                    mask = states[:, c] == 1
                    states[mask, a], states[mask, b] = (
                        states[mask, b].copy(),
                        states[mask, a].copy(),
                    )
                keep &= states[:, 2 * j] + states[:, 2 * j + 1] == 1
            assert keep.sum() <= 2 ** (n - n // 2)
    # Also check noncommuting quantum projections. Earlier witness bits may be mixed later.
    for _ in range(24):

        def embed(mat, sites):
            z = sites + [j for j in range(4) if j not in sites]
            idx = np.arange(16).reshape([2] * 4).transpose(z).ravel()
            out = np.zeros((16, 16), complex)
            out[np.ix_(idx, idx)] = np.kron(mat, np.eye(4))
            return out

        def unitary():
            mat = np.eye(4, dtype=complex)
            mat[1:3, 1:3] = np.linalg.qr(
                rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            )[0]
            return mat

        z = np.diag([0, 1, 1, 0])
        A = embed(unitary(), [1, 3])
        B = embed(unitary(), [0, 3]) @ A
        P = A.conj().T @ embed(z, [0, 1]) @ A
        Q = B.conj().T @ embed(z, [2, 3]) @ B
        assert np.count_nonzero(np.linalg.eigvalsh(P + Q) > 2 - 1e-9) <= 4
        close(np.trace(P @ Q), 4)
    print(
        "Integer budgets, 80 staggered classical schedules and 24 coherent pairs passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    phase_test()
    distant_signs()
    protected()
    swaps()
    shatter()
    indexed()
    nested()
    for name in ("probe", "access", "nested"):
        out = subprocess.check_output(
            [sys.executable, "-B", "visibility.py", "--table", name], cwd=HERE
        )
        assert out == (HERE / (name + ".csv")).read_bytes()
    print("Three tables reproduced.")
