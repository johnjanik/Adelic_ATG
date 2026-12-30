"""Verify the modular calculations for the untagged and tagged experiments."""
import argparse
import numpy as np
import sympy as sp
from scipy.linalg import expm
from incidence import cubes, dist, pairs, save, shell, valid

if not __debug__:
    raise SystemExit("Run without -O to check the identities.")

errors = {}


def check(name, lhs, rhs, tol=2.e-11):
    error = np.max(np.abs(np.asarray(lhs)-rhs))
    assert error < tol, (name, error)
    errors[name] = max(errors.get(name, 0), float(error))


def eiglog(R):
    vals, U = np.linalg.eigh(R)
    assert min(vals) > 0
    return (U*np.log(vals))@U.T


def entropy_cost(R):
    vals = np.linalg.eigvalsh(R)
    return sum(vals*np.log(len(R)*vals))


def distance(r, s):
    return np.linalg.norm(r-s, "nuc")/2


def kron3(A):
    return np.kron(np.kron(A, A), A)


def write(name, header, rows):
    save(name, header, [[f"{v:.12g}" for v in row] for row in rows])


D = np.array(dist)
eye = np.eye(20)
C = (D == 3).astype(float)
cube_d = np.array([[(i ^ j).bit_count() for j in range(8)] for i in range(8)])
flip = (cube_d == 1).astype(float)
embedded = []
for m, c in zip(pairs, cubes):
    order = sorted(c, key=lambda k: [i in shell[k] for i, _ in m])
    J = eye[:, order]
    check("cube distances", J.T @ D @ J, cube_d)
    embedded.append(J)

V = np.vstack([J.T for J in embedded])/np.sqrt(6)
check("matching isometry", V.T @ V, eye)
check("coherent complement", V @ C, np.kron(np.eye(15), np.eye(8)[::-1]) @ V)
J0 = embedded[0]
P = J0 @ J0.T
N = np.diag([int(0 in a)+int(1 in a) for a in shell])
I8 = np.eye(8)
X = np.eye(2)[::-1]


def modular_checks():
    # A pair algebra's count is central. Another exchange changes it.
    def exchange(i, j):
        return np.column_stack([eye[:, shell.index(w ^ {i, j})] if valid(w, (i, j))
                                else np.zeros(20) for w in shell])

    E, B = exchange(0, 1), exchange(1, 2)
    q = np.diag([float(1 in a) for a in shell])
    check("within-pair center", N @ E, E @ N)
    assert np.linalg.norm(N @ B-B @ N, 2) == 1
    for t in (.13, .42, .91, np.pi/2):
        U, W = expm(1j*t*E), expm(1j*t*B)
        diff = U @ q @ U.conj().T-W @ q @ W.conj().T
        check("overlap distance", np.linalg.norm(diff, 2), np.sqrt(1-np.cos(t)**4))
    source = eye[:, 0]
    limiting = expm(-.5j*np.pi*(D == 1)) @ source
    compatible_cube = next(J for J in embedded if np.linalg.norm(J.T @ source))
    check("weak limit paired leakage",
          np.linalg.norm((eye-compatible_cube @ compatible_cube.T) @ limiting)**2, 34/75)

    rows = []
    losses = []
    for x in (.0001, .001, .01, .05, .2, .5, .8, .95):
        beta = np.arctanh(x)
        M = x**D
        R = M/20
        H = eiglog(M)
        pair = (np.eye(2)+x*X)/2
        cube = kron3(pair)
        check("opposite product", np.trace(R @ B), .6*x)
        check("pinched trace", np.trace(P @ R), .4)
        other = eye-P
        delta = distance(R, P @ R @ P+other @ R @ other)
        expected = x*(np.sqrt(6)*(1+x)+3*np.sqrt(2)*(1-x))/10
        check("sharp pinching cost", delta, expected)
        sv = np.linalg.svd(P @ R @ other, compute_uv=False)
        check("singular values", sv, np.sort([x*np.sqrt(6)*(1+x)/10]+
                                             [x*np.sqrt(2)*(1-x)/10]*3+[0.]*16)[::-1])
        F = sum(J @ J.T @ R @ J @ J.T for J in embedded)/6
        check("forgotten channel", F, R*np.where((D == 1) | (D == 2), 1/3, 1))
        hf = eiglog(20*F)
        tagged = V @ R @ V.T
        for i, J in enumerate(embedded):
            sl = slice(8*i, 8*i+8)
            check("tagged density", 15*tagged[sl, sl], cube)
            check("conditional logarithm", eiglog(8*J.T @ R @ J/.4),
                  beta*flip-3*np.log(np.cosh(beta))*I8)
        loss = entropy_cost(R)-entropy_cost(cube)
        assert loss > 0
        sharp = cube*np.where((cube_d == 1) | (cube_d == 2), 7/13, 1)
        hretry = eiglog(8*sharp)
        check("same endpoints after retry", sharp[0, 7], x**3/8)
        assert H[0, -1] > 0 and hretry[0, 7] > 0 and hf[0, -1] > 0
        # Exact locality of a product is tested by all its one-factor reductions.
        A = np.trace(sharp.reshape(2, 4, 2, 4), axis1=1, axis2=3)
        check("retry marginal", A, (np.eye(2)+(7/13)*x*X)/2)
        assert np.linalg.norm(kron3(A)-sharp) > 1e-12

        u = np.pi/(2*beta)
        U = expm(-1j*u*H)
        initial = J0[:, 0]
        leak = np.linalg.norm(other @ U @ initial)**2
        success = abs((C @ initial).T @ U @ initial)**2
        check("uniform shells", leak, 2/3*(1-success-abs(initial.T @ U @ initial)**2))
        if x == .0001:
            assert abs(leak-34/75) < 1e-5
        rows.append((x, beta, delta, loss, loss/x**2, leak, success))
        losses.append((x, H[0, -1], hf[0, -1], hretry[0, 7],
                       abs(expm(-1j*u*hf)[0, -1])**2, abs(expm(-1j*u*hretry)[0, 7])**2))
    write("sectors", "x beta minimum_trace_distance entropy_loss_nats loss_over_x2 leakage success", rows)
    write("alternatives", "x global_link forgotten_link retry_link forgotten_success retry_success", losses)


def dynamics():
    results = []
    rng = np.random.default_rng(85)
    W = rng.standard_normal((20, 20))+1j*rng.standard_normal((20, 20))
    R = W @ W.conj().T/np.linalg.norm(W)**2
    flagged = [J.T @ R @ J/6 for J in embedded]
    dephased = R*np.where((D == 1) | (D == 2), 1/3, 1)
    check("forget anywhere on input", sum(J @ r @ J.T for J, r in zip(embedded, flagged)), dephased)
    for k in range(17):
        t = k*np.pi/32
        U = expm(-1j*t*flip)
        psi = np.kron(np.eye(15), U) @ V
        probs = sum(abs(J @ U @ J.T)**2 for J in embedded)/6
        target = np.cos(t)**(6-2*D)*np.sin(t)**(2*D)/np.array([1., 3., 3., 1.])[D]
        check("all transition probabilities", probs, target)
        check("normalization", probs.sum(axis=0), 1)
        check("no loss before readout", psi.conj().T @ psi, eye)
        if k == 16:
            check("terminal coherence", psi, 1j*V @ C)
            check("terminal channel",
                  sum(J @ U @ r @ U.conj().T @ J.T for J, r in zip(embedded, flagged)), C @ dephased @ C)
        results.append((t, *[probs[:, 0][D[:, 0] == j].sum() for j in range(4)],
                        np.linalg.norm((np.eye(120)-V @ V.T) @ psi, 2)))
    write("motion", "t weight_0 weight_1 weight_2 weight_3 coherent_range_defect", results)


def exact():
    x = sp.Symbol("x")
    # Complement entry as a signed spectral average on words and on the paired cube.
    def derivative(degree, dims, y, z):
        levels = [1+d*y*x+(-1)**k*d*z*x*x+(-1)**k*x**3 for k, d in enumerate(degree)]
        return sum((-1)**k*n*sp.diff(L, x)/L for k, (n, L) in enumerate(zip(dims, levels)))/sum(dims)

    a = sp.Rational(1, 3)
    d = derivative([9, 3, -1, -3], [1, 5, 9, 5], a, a)
    assert sp.factor(d-4*x*x/((1-x*x)*(1+x*x)*(3*x*x-4*x+3))) == 0
    b = sp.Rational(7, 13)
    data = [3, 1, -1, -3], [1, 3, 3, 1]
    z = derivative(*data, b, b)
    prod = (1-x*x)*(13*x*x-20*x+13)*(13*x*x-8*x+13)*(13*x*x+8*x+13)*(13*x*x+20*x+13)
    assert sp.factor(z-108*x*x*(351*x**4+862*x*x+351)/prod) == 0
    assert sp.factor(derivative(*data, 1, 1)) == 0
    # Entire distance-dependent generator, including two-flip amplitudes.
    b1, b2, b3 = sp.symbols("b1 b2 b3")
    B1, B2, B3 = [sp.Matrix((cube_d == i).astype(int)) for i in (1, 2, 3)]
    H = b1*B1+b2*B2+b3*B3
    assert H[0, -1] == b3 and (H**2)[0, -1] == 6*b1*b2
    assert (B1**3)[0, -1] == 6
    print("Exact signed logarithm derivatives and cube moments verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="regenerate vector figures")
    args = parser.parse_args()
    exact()
    modular_checks()
    dynamics()
    if args.plot:
        from figures import draw
        draw()
    for name, e in errors.items():
        print(f"{name:36s}{e:.3e}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
