"""Independent matrix checks of the detector, quiet ports and modular clocks."""
import argparse
from itertools import combinations, product
from math import pi, sqrt
import numpy as np
from scipy.linalg import expm
from ports import L, write

errors = {}
ports = [np.asarray(B, dtype=float) for B in L]
I = np.eye(8)


def check(name, a, b, tol=2.e-11):
    err = float(np.max(abs(np.asarray(a)-b)))
    assert err < tol, (name, err)
    errors[name] = max(errors.get(name, 0.), err)


def dist(a, b):
    return np.linalg.norm(a-b, "nuc")/2


def outer(v):
    return np.outer(v, v.conj())


def rows(name, headers, data):
    write(name, headers, [[f"{v:.12g}" for v in row] for row in data])


def words(r):
    return list(combinations(range(2*r), r))


def arrows():
    # Arbitrary address phases cancel at the support.
    V = np.array([[0., 0.], [1., 0.]])
    D = np.diag([0., 1., 1., 0.])
    Z = np.diag([0., -1., 1., 0.])
    for phase in (0., .437, 1.4, -2.72):
        T = np.exp(1j*phase)*np.kron(V, V.T)
        B = T+T.conj().T
        check("square of opposite exchange", B@B, D)
        check("signed difference of paths", T@T.conj().T-T.conj().T@T, Z)
    # A genuinely coherent pointer can use the exchange and a conditional undo.
    R = B+np.eye(4)-D
    A = np.kron(B, np.array([[0., -1.], [1., 0.]]))
    for t in (.03, .7, 1.2):
        U = expm(t*A)
        check("exchange then return", R @ U[1::2, ::2], np.sin(t)*D)
        check("no motion on equal levels", U[::2, ::2], np.eye(4)+(np.cos(t)-1)*D)


def assembly(r, alpha, leak):
    W = words(r)
    # The only signals used here are directed opposite products.
    G = np.zeros((8*len(W), 8*len(W)))
    J = np.eye(len(W))
    Z = 0*J
    for j in range(1, 2*r):
        T = np.zeros_like(J)
        for b, w in enumerate(W):
            if 0 not in w and j in w:
                T[W.index(tuple(sorted(set(w) ^ {0, j}))), b] = 1
        D = (T+T.T)@(T+T.T)
        Z += T@T.T-T.T@T
        G += np.kron(D, ports[j])
    check("pivot sign from arrows", Z/r, np.diag([1 if 0 in w else -1 for w in W]))
    G += alpha/sqrt(2)*(np.kron(J, ports[6])+np.kron(Z/r if leak else J, ports[7]))
    return G


def compare():
    for r in range(1, 4):
        W = words(r)
        for alpha in (0., sqrt(r/3), .38):
            H0, H1 = [assembly(r, alpha, flag) for flag in (False, True)]
            freq = sqrt(r+alpha**2)
            for H in [H0, H1]:
                check("real skew", H, -H.T)
                check("generator square", H@H, -freq**2*np.eye(len(H)))
            check("same spectra", np.linalg.eigvalsh(1j*H0), np.linalg.eigvalsh(1j*H1))
            N = len(W)
            for t in (.37, 1.02, pi/(2*freq)):
                a, b = np.cos(t*freq), np.sin(t*freq)/freq
                U0, U1 = [expm(t*H).reshape(N, 8, N, 8) for H in (H0, H1)]
                check("all position transition laws", U0**2, U1**2)
                for start in range(8):
                    dark = [i for i in range(8) if (i ^ start) not in range(1, 2*r)]
                    for B in [U0, U1]:
                        check("literal return", B[:, start, :, start], a*np.eye(N))
                        for j in range(1, 2*r):
                            d = np.diag([float((0 in w) != (j in w)) for w in W])
                            check("bright operator", B[:, start ^ j, :, start],
                                  b*ports[j][start ^ j, start]*d)
                    for data, marked in [(U0, False), (U1, True)]:
                        v = np.stack([data[i, dark, i, start] for i in range(N)])
                        Q = v @ v.T
                        q = a*a+b*b*alpha*alpha
                        different = np.array([[(0 in u) != (0 in w) for u in W] for w in W])
                        check("quiet Gram matrix", Q, np.where(marked & different, a*a, q))
                        if q > 1.e-8:
                            observed = dist(outer(v[0]), outer(v[-1]))/q
                            overlap = a*a/q if marked else 1.
                            check("quiet path distinguishability", observed,
                                  np.sqrt(max(0., 1-overlap**2)), 3.e-8)
                        if b*b > 1.e-8:
                            attenuation = r*b*b/(1-Q[0, -1])
                            check("eventual pivot coherence", attenuation,
                                  r/(r+alpha**2) if marked else 1.)


def extra_bit():
    # Silence defined as exact return of the visible position. An unobserved
    # neutral two-state memory, initially 0, defeats a one-time position test.
    for r in (1, 2, 3):
        W = words(r)
        amp = sqrt(r/6)
        n = len(W)
        K = assembly(r, 0, False)
        A = np.kron(K, np.diag([1., -1.]))
        M = np.kron(I, [[0., -1.], [1., 0.]])
        Z = np.diag([1. if 0 in w else -1. for w in W])
        relative = np.diag([1. if (0 in w) != (1 in w) else -1. for w in W])
        G = [A+amp*np.kron(B, M) for B in (np.eye(n), Z, relative)]
        freq = sqrt(r+amp**2)
        angle = np.arccos(1/sqrt(8))/freq
        UU = []
        for k, H in enumerate(G):
            check("memory square", H@H, -freq**2*np.eye(16*n))
            U = expm(angle*H)
            UU.append(U)
            t = U.reshape(n, 8, 2, n, 8, 2)
            for start in range(8):
                v = np.stack([t[i, start, :, i, start, 0] for i in range(n)])
                z = np.diag([np.eye(n), Z, relative][k])
                check("return with hidden bit", v@v.T, (1+np.outer(z, z))/8)
                if k == 2 and r > 1:
                    available = [i for i, w in enumerate(W) if (0 in w) != (2 in w)]
                    check("global complement protected", v[::-1], v)
                    assert set(z[available]) == {-1., 1.}
                    overlaps = v[available]@v[available].T
                    check("relative orientation exposed", overlaps.min(), 0.)
                check("memory hit at first port", t[:, start ^ 1, 0, :, start, 0],
                      sqrt(.75/r)*ports[1][start ^ 1, start]*
                      np.diag([float((0 in w) != (1 in w)) for w in W]))
        for U in UU[1:]:
            check("all memory position laws", UU[0]**2, U**2)


def full_clock():
    # Hit at pivot, then remove that pair and recurse. For this fixed matching
    # the first pivot of each surviving list is the even-numbered site.
    cube = list(product((0, 1), repeat=3))
    Y = np.array([[sum(a != b for a, b in zip(w, u)) for w in cube] for u in cube])
    for x in (.001, .05, .2, .5, .8):
        for leak in (False, True):
            R = x**Y/8
            P = 1.
            for r in (3, 2, 1):
                k = 3-r
                a, b = .4, np.sqrt(.84/(4*r/3))
                q = a*a+r/3*b*b
                same = np.array([[w[k] == u[k] for u in cube] for w in cube])
                g = np.where(same | (not leak), q, a*a)
                R = R*b*b/(1-g)
                P /= r
            c = .75 if leak else 1.
            check("whole branch weight", np.trace(R), P)
            R /= P
            check("whole branch state", R, (x*c)**Y/8)
            beta = np.arctanh(x*c)
            val, Q = np.linalg.eigh(R)
            log = (Q*np.log(val))@Q.T
            check("modular exchange", log, beta*(Y == 1)-3*np.log(2*np.cosh(beta))*I)
            for t in (.35, .81, pi/2):
                T = expm(-1j*t/np.arctanh(x)*log)
                check("modular success", abs(T[7, 0])**2,
                      np.sin(t*beta/np.arctanh(x))**6)
    rates = []
    for x in (1.e-7, .001, .01, .05, .2, .5, .8):
        b, g = np.arctanh(x), np.arctanh(.75*x)
        rates.append((x, b, g, g/b, np.sin(pi*g/(2*b))**6, b/g))
    rows("clocks", "x ideal_rate quiet_leak_rate rate_ratio success_at_ideal_time time_ratio", rates)


def quiet_tradeoff():
    summary = []
    for alpha in (.125, .4, 1., sqrt(3), 3.):
        r = 3
        freq = sqrt(r+alpha**2)
        for tau in (.15, .4, .8, 1.):
            theta = tau*pi/2
            a, b = np.cos(theta), np.sin(theta)/freq
            q = a*a+b*b*alpha**2
            overlap = a*a/q
            d = sqrt(max(0., 1-overlap**2))
            keep = (1-q)/(1-q*overlap)
            summary.append((alpha, tau, q, overlap, d, keep))
    rows("silence", "alpha fraction_of_resonance dark_prob overlap distinguishability coherence_on_retry", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    arrows()
    compare()
    extra_bit()
    full_clock()
    quiet_tradeoff()
    if args.plot:
        from figures import draw
        draw()
    for name, value in errors.items():
        print(f"{name:36s}{value:.3e}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
