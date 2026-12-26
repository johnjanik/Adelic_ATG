"""Independent numerical and combinatorial checks for Adelic ATG 35."""
from fractions import Fraction as F
from itertools import product
from math import comb, isclose, log, pi
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

import recovery as f

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "phase"))
import phase


def overlap_lp(n, ungrouped=False):
    """Find an arbitrary common law Q maximizing its minimum overlap.

    Only outcomes possible for at least one packet are needed. A common
    distribution never gains by assigning mass outside that union.
    Use full cell/answer outcomes at n=1,2. At larger n collapse cells
    conditional on each branch, whose position law is word-independent.
    """
    if ungrouped:
        # Four signal cells with a deterministic reference answer.
        common = {(i, 1): 1/8 for i in [4, 36, 60, 28]}
        local = [common | {(i, y): 1/16 for i in range(0, 64, 8)} for y in [0, 1]]
    else:
        local = [{"?": .5, y: .5} for y in [0, 1]]

    output_index, packet_rows = {}, []
    for w in product([0, 1], repeat=n):
        packet = []
        for outcomes in product(*(local[i].items() for i in w)):
            key, probabilities = zip(*outcomes)
            j = output_index.setdefault(key, len(output_index))
            packet.append((j, float(np.prod(probabilities))))
        packet_rows.append(packet)

    # Variables t, Q_y and individual overlap masses z_wy.
    # Require 0 <= z_wy <= P_wy, z_wy <= Q_y and sum_y z_wy >= t.
    m = len(output_index)
    bounds = [(0, 1)] * (m+1)
    ri, ci, data = [], [], []
    for w, packet in enumerate(packet_rows):
        ri.append(w)
        ci.append(0)
        data.append(1)
        for j, p in packet:
            v = len(bounds)
            bounds.append((0, p))
            row = len(packet_rows) + v - (m+1)
            ri.extend([row, row, w])
            ci.extend([v, j+1, v])
            data.extend([1, -1, -1])
    matrix = coo_matrix((data, (ri, ci))).tocsr()
    total = np.zeros(len(bounds))
    total[1:m+1] = 1
    objective = np.zeros(len(bounds))
    objective[0] = -1
    result = linprog(objective, A_ub=matrix, b_ub=np.zeros(matrix.shape[0]),
                     A_eq=total[None, :], b_eq=[1], bounds=bounds, method="highs")
    assert result.success, result.message
    return -result.fun


def simulations():
    for n in range(1, 7):
        _, overlap, _ = f.simulate(n)
        value = overlap_lp(n, ungrouped=n <= 2)
        assert isclose(value, float(overlap), abs_tol=1e-9)
        print(f"Optimal packet overlap from the linear program, n={n}   {value:.10g}")
    for n in [1, 2, 3, 4, 8, 16, 32, 64, 128, 256, 1024]:
        masses = f.allocation(n)
        k, overlap, error = f.simulate(n)
        assert sum(masses) == 1 and error + overlap == 1
        assert all(p <= F(comb(n, j)*2**j, 2**n) for j, p in enumerate(masses))
        low = sum(comb(n, j) for j in range(k))
        c = sum(comb(n, j)*2**j for j in range(k))
        assert c < 2**n <= c + comb(n, k)*2**k
        assert overlap == F(low*2**k+2**n-c, 2**(n+k))
    assert f.simulate(1)[2] == F(1, 4)
    assert f.simulate(2)[2] == F(3, 8)
    assert f.simulate(8)[2] == F(1625, 2048)
    assert abs(f.binary_entropy(f.exponent()) + f.exponent() - 1) < 1e-13


def entropy(eigenvalues):
    assert eigenvalues.min() >= -2e-12
    p = eigenvalues[eigenvalues > 1e-14]
    return -p @ np.log2(p)


def loss(block):
    # The unnormalized block automatically contributes its own probability.
    return entropy(np.diag(block)) - entropy(np.linalg.eigvalsh(block))


def off_norm_sq(matrix):
    return np.sum(abs(matrix - np.diag(np.diag(matrix)))**2)


def information_checks(K, A, info):
    """Calculate label information before and after several finite POVMs."""
    N = A.shape[0]
    # A rank-one measurement consists of the columns of a coisometry B.
    # Include position, the Fourier basis and a nonorthogonal complex frame.
    U = np.fft.fft(np.eye(N), norm="ortho")
    frame = np.concatenate([np.eye(N), U], axis=1) / np.sqrt(2)
    lower = off_norm_sq(A)/(24*N*log(2))
    conditional = sum(entropy(np.linalg.eigvalsh(row/N)) for row in K)
    weights_y = np.trace(K, axis1=1, axis2=2)/N
    chi = entropy(weights_y) + np.log2(N) - conditional
    for index, B in enumerate([np.eye(N), U, frame]):
        assert np.allclose(B @ B.conj().T, np.eye(N))
        # Compute P(y,z) directly as Tr(K_y M_z)/N.
        joint = np.einsum("ij,yij->yj", B.conj(), K @ B).real/N
        assert np.allclose(joint.sum(axis=1), weights_y)
        classical = entropy(weights_y)+entropy(joint.sum(axis=0))-entropy(joint.ravel())
        delta = chi-classical
        assert delta >= lower-1e-12
        if index == 0:
            assert abs(delta-info["posterior"]) < 1e-12
    print(f"Checked information loss for three measurements. Universal bound {lower:.10g} bits.")


def matrix_checks(k):
    info = f.grid(k)
    L, rows = phase.matrix(3, k)
    N = len(rows)
    W = np.zeros((N, N), dtype=np.int64)
    for i, row in enumerate(rows):
        for j, value in row.items():
            W[i, j] = value
    inside = np.arange(N) % (2**(k-1)) == 0
    integral = np.arange(N) % (2**k) == 0
    A = W[inside].T @ W[inside] / L**2
    identity = np.eye(N)
    assert np.array_equal(A @ A, A)
    assert np.array_equal(A[integral], identity[integral])
    assert off_norm_sq(A) == info["off"]
    expected = [F(1), F(0)]
    for sign, truth, law in zip([1, -1], expected, f.packet()):
        z = np.array(phase.local_inputs(3, k, sign), dtype=np.int64)
        assert not np.any(z[integral])
        y = W @ z
        assert F(int(y[inside] @ y[inside]), int(y @ y)) == truth
        assert law == {(False, True): F(1, 2), (True, bool(truth)): F(1, 2)}

    tilt = 1.5*identity + .5*A
    rho = tilt / np.trace(tilt)
    assert abs(loss(rho) - info["tilt"]) < 1e-12
    eig, u = np.linalg.eigh(tilt)
    for t in [0, .25, 1, 2, 3.5]:
        flow = (u * eig**(1j*t*pi/log(2))) @ u.T
        assert abs(off_norm_sq(flow) - f.grid(k, t)["time_signal"]) < 1e-10
    assert info["time_signal"] > 0
    if k != 3:
        return

    # Full channel rows, each posterior block and the two marginals.
    K = []
    for i in range(N):
        D = np.zeros_like(A)
        D[i, i] = 1
        r = float(integral[i])/sum(integral)
        K.extend([.5*(D+r*A), .5*r*(identity-A)])
    K = np.array(K)
    assert np.array_equal(K.sum(axis=0), identity)
    assert np.array_equal(2*K[::2].sum(axis=0)-identity, A)
    assert np.linalg.matrix_rank(K.reshape(2*N, N*N)) == info["rank"] == 65
    assert abs(sum(loss(row/N) for row in K) - info["posterior"]) < 1e-12
    # Use a different faithful prior, constant on the two active spheres.
    weights = np.ones(N)
    s1 = inside & ~integral
    s3 = np.arange(N) % 2 == 1
    weights[s1], weights[s3] = 3, 2
    weights /= sum(weights)
    root = np.sqrt(weights)
    posterior = sum(loss(row*root[:, None]*root[None, :]) for row in K)
    prediction = .5*(sum(weights[s1])*f.binary_entropy(.25)
                     + sum(weights[s3])*f.binary_entropy(1/16))
    assert abs(posterior-prediction) < 1e-12
    # Restriction to integral cells alone misses all the posterior coherence.
    assert all(off_norm_sq(row[integral][:, integral]) == 0 for row in K)
    information_checks(K, A, info)
    graph = np.any(K != 0, axis=0)
    for j in range(N):
        graph |= graph[:, [j]] & graph[[j], :]
    assert int(graph.sum()) == info["algebra"] == 568


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain the assertions.")
    for k in [3, 4]:
        matrix_checks(k)
        print(f"Verified projection, packets, trace tilt and modular time on {4**k} cells.")
    print("Verified the rank, algebra and posterior losses for two faithful priors on 64 cells.")
    simulations()
    print("Verified exact allocation and entropy root.")
