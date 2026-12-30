"""Matrix checks for pulse sufficiency and the synchronized endpoint experiment."""
import argparse
import csv
from fractions import Fraction as F
from math import comb, pi, sqrt

import numpy as np
from scipy.linalg import block_diag, expm
from sympy import Poly, QQ, symbols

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


# Active matter gates from the preceding rejection study (480ecb7).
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


def exact_means():
    # Haar mean over a full phase of a polynomial in cos(2t).
    c = symbols("c")

    def avg(poly):
        val = 0
        for (k,), coef in Poly(poly, c, domain=QQ).terms():
            if k % 2 == 0:
                val += coef*comb(k, k//2)/2**k
        return val

    p = F(3, 4)*(1-c*c)
    x, y = c*(1-p/3), c*p
    for poly, val in ((x, 0), (y, 0), (x*y, F(21, 256)), (x*x, F(113, 256)),
                      (y*y, F(9, 256)), ((p-F(1, 2))**2, F(11, 128))):
        assert avg(poly) == val, (poly, avg(poly), val)
    assert (x-(15*c+4*c**3-3*c)/16).expand() == 0
    assert (y-3*(c-(4*c**3-3*c))/16).expand() == 0


def weights(r):
    return np.array([(1+r)**2, 1-r*r, 1-r*r, (1-r)**2])/4


def projector(A):
    return A @ A.conj().T


def block(V, i, j):
    d = V.shape[0]//4
    return V[d*i:d*(i+1), d*j:d*(j+1)]


def probabilities(V):
    # All four position experiments with maximally mixed matter.
    d = V.shape[0]//4
    a = V.reshape(4, d, 4, d)
    return np.sum(abs(a)**2, axis=(1, 3))/d


def rotation(k):
    t = np.arctan(k)
    L = np.eye(4)
    L[1:3, 1:3] = [[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]]
    return L


def word(j):
    return np.eye(4)[:, j:j+1]


def clock(sign, k):
    g1, g2, g3 = gates(sign)
    L = rotation(k)
    W = kron(L, Id) @ block_diag(Id, g1, g2 @ g1, g3 @ g2 @ g1)
    H = W @ kron(I4+ladder, Id) @ W.T
    return W, H


def time_algebra(W, H, k):
    # Project onto the span of dressed clock units by tracing out matter.
    def expect(A):
        B = W.T @ A @ W
        R = B.reshape(4, 36, 4, 36).trace(axis1=1, axis2=3)/36
        return W @ kron(R, Id) @ W.T

    base = kron(word(0), Id)
    mid = kron(np.diag([0, 1, 1, 0]), Id)
    deriv = mid @ H @ base
    marked = kron(projector(word(1)), Id)
    tangent = kron(projector(rotation(k) @ word(1)), Id)
    check("incident direction", projector(deriv)/3, tangent)
    check("incident projection retained", expect(tangent), tangent)
    mismatch = np.linalg.norm(marked-expect(marked))**2/144
    check("marked projection defect squared", mismatch, 3/8*(k/(1+k*k))**2)

    # Four small clock rays generate all matrix units by multiplication.
    rays = np.hstack([expm(-1j*(I4+ladder)*j*pi/8)[:, :1] for j in range(4)])
    gram = rays.conj().T @ rays
    assert abs(np.linalg.det(rays)) > .01 and abs(gram).min() > .01
    for j in range(4):
        Hj = expm(-1j*H*j*pi/8)
        check("endpoint orbit", projector(Hj @ base),
              W @ kron(projector(rays[:, j:j+1]), Id) @ W.T)
    return mismatch


def measured_error(V):
    # Inputs carry only the two orthogonal endpoint subspaces. No stored bit.
    d = V.shape[0]//4
    A, B = V[:, :d], V[:, -d:]
    difference = (projector(A)-projector(B))/d
    yes = np.arange(d, 2*d)
    no = np.setdiff1d(np.arange(4*d), yes)
    norm = sum(np.abs(np.linalg.eigvalsh(difference[np.ix_(idx, idx)])).sum()
               for idx in (yes, no))
    return .5-.25*norm


def signal(recs):
    # recs are the full transition tables at equally spaced times.
    d = recs[:, 1, 0]-recs[:, 1, 3]
    b = recs[:, 1, 0]+recs[:, 1, 3]-.5
    check("stationary cross term", np.mean(d*b), 0)
    rs = (.20, .57)  # Enlarged biases test the identities, separate from the Haar data.
    g = []
    for r in rs:
        F1 = (recs @ weights(r))[:, 1]
        check("single output polynomial", F1, .25+.5*r*d+.5*r*r*b)
        g.append(4*np.mean((F1-.25)**2)/r**2)
    u, v = np.square(rs)
    estimate = (v*g[0]-u*g[1])/(v-u)
    check("two settings recover mean square", estimate, np.mean(d*d))
    return [*g, estimate, np.mean(d*d)]


def paths():
    rows, histories = [], []
    times = np.arange(16)*pi/16
    t_opt = .5*np.arccos(1/sqrt(3))
    for sign in (-1, 1):
        for k in (0., .5, 1., 2.):
            W, H = clock(sign, k)
            f = (1-k*k)/(1+k*k)
            defect = time_algebra(W, H, k)
            tail = expm(-1j*pi/2*H)
            check("terminal middle shift", block(tail, 2, 1), f*kron(S, I3, I3))
            check("terminal endpoint", projector(block(tail, 3, 0)), Id)
            # Restricted relative density. Address sign cancels on this region.
            for a in (.24, -.3):
                D = expm(-a*H).reshape(4, 36, 4, 36)
                K = expm(-a*(I4+ladder))
                inner = rotation(k)[1:3, 1:3]
                expect = kron(I, K[1, 1]*Id)+kron(inner @ X @ inner.T,
                                                  K[1, 2]*kron(S, I3, I3))
                check("timed middle tilt", D[1:3, :, 1:3, :].reshape(72, 72), expect)
                check("untimed tilt", np.trace(D, axis1=0, axis2=2), np.trace(K)*Id)
            r = .31
            records, obs = [], []
            for t in times:
                V = expm(-1j*t*H)
                M = probabilities(V)
                records.append(M)
                p = 3*np.cos(t)**2*np.sin(t)**2
                c = np.cos(2*t)
                check("named position contrast", M[1, 0]-M[1, 3], f*p*c)
                J = kron(rotation(k).T, Id) @ V
                R = probabilities(J)
                check("incident contrast", R[1, 0]-R[1, 3], p*c)
                for j in (0, 3):
                    A = block(V, 1, j)
                    check("scalar conditional effects", A.conj().T @ A, M[1, j]*Id)
                v, w = M @ weights(r), R @ weights(r)
                x, y, z = v[0]-v[3], v[1]-v[2], w[1]-w[2]
                check("endpoint mean", x, r*c*(1-p/3))
                check("marked mean", y, r*f*c*p)
                check("incident mean", z, r*c*p)
                if sign == 1 and t < pi/2+.001:
                    histories.append([k, t, *v, x, y, z])
                obs.append([x/r, y/r, z/r])
            x, y, z = np.array(obs).T
            for shift in range(5):
                c = np.cos(shift*pi/8)
                check("relative delay", np.mean(y*np.roll(x, -shift)), f*3*c*(9-2*c*c)/256)
            check("separate means", np.mean(obs, axis=0), 0)
            check("marked synchronized", 256*np.mean(x*y), 21*f)
            check("incident synchronized", 256*np.mean(x*z), 21)
            check("endpoint variance of means", 256*np.mean(x*x), 113)
            g = signal(np.array(records))
            check("marked mean square", g[2], 9*f*f/256)
            V = expm(-1j*t_opt*H)
            err = measured_error(V)
            delta = f/(2*sqrt(3))
            check("sharp record loss", err, (2-abs(delta)-sqrt(2+delta**2))/4)
            if sign == 1:
                rows.append([k, f, defect, np.mean(x*y), np.mean(x*z), g[2], err])
    save("directions.csv", "tan_theta f marked_defect_squared XY_over_r2 XK_over_r2 "
         "mean_square_contrast best_label_error", rows)
    save("histories.csv", "tan_theta t P0 P1 P2 P3 X Y K", histories)

def arbitrary_groups():
    # Generate independent logarithms of a prescribed terminal exchange.
    # The integral is exact on the sampling grid for these integer frequencies.
    rng = np.random.default_rng(31191)
    rows, d = [], 3
    for case, k in enumerate((0., .35, .65, 1., 1.5)):
        R = rotation(k)
        swap = np.fliplr(I4)
        end = kron(R @ swap @ R.T, np.eye(d))
        vals, U = np.linalg.eigh(end)
        freq = []
        for sign in (-1, 1):
            indices = np.where(sign*vals > 0)[0]
            a = rng.standard_normal((len(indices),)*2)
            u = np.linalg.qr(a)[0]
            U[:, indices] = U[:, indices] @ u
            freq.extend(4*np.arange(len(indices))+int(1-sign))
        freq = np.array(freq)
        def step(t):
            return (U*np.exp(-1j*freq*t)) @ U.T

        check("random terminal exchange", step(pi/2), end)
        mats = np.array([probabilities(step(i*pi/64)) for i in range(64)])
        assert np.allclose(mats.sum(axis=1), 1.)
        A, B, estimate, actual = signal(mats)
        if k == 1:
            check("zero contrast, nonzero background", actual, 0.)
            assert A > 1e-6
        else:
            assert actual > .0001
        rows.append([case, k, A, B, estimate, actual])
    save("recovery.csv", "case tan_theta G_at_020 G_at_057 estimated direct", rows)


def history_cost():
    rows = []
    for k in (0., .5, 1.):
        _, H = clock(1, k)
        P1 = kron(projector(word(1)), Id)
        for fraction in (.13, .3, .5, .85):
            t = pi*fraction/2
            step = expm(-1j*t*H)
            last = expm(-1j*(pi/2-t)*H)
            for j in (0, 3):
                state = step[:, 36*j:36*(j+1)]
                p = np.trace(state.conj().T @ P1 @ state).real/36
                for m in (0., .4, 1.):
                    # Pointer coupling |no> and |yes> have overlap m.
                    tagged = np.vstack((state+(m-1)*P1 @ state,
                                        sqrt(1-m*m)*P1 @ state))
                    out = kron(I, last) @ tagged
                    prob = np.linalg.norm(out.reshape(2, 4, 36, 36)[:, 3-j])**2/36
                    check("unassisted endpoint survival", prob, 1-2*p*(1-p)*(1-m))
                    if j == 0:
                        rows.append([k, fraction, m, p, prob])
    save("measurement.csv", "tan_theta time_fraction overlap P1 success_from_zero", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true", help="redraw the vector figures")
    args = parser.parse_args()
    exact_means()
    paths()
    arbitrary_groups()
    history_cost()
    if args.plot:
        from figures import draw
        draw()
    print("Polynomial time averages passed exactly.")
    print("Maximum absolute discrepancies")
    for name, value in errors.items():
        print(f"{name:39s}{value:.3e}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
