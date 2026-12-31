"""Arithmetic and finite checks for 'Where is a persistent record?'.

Run in this directory with OPENBLAS_NUM_THREADS=1 python3 -B checks.py.
Only the certified window integrals are imported from an earlier study.
"""

import csv
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "fronts"))
import check_fronts as win


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


def tabulate(name, header, rows):
    with open(name + ".csv", "w", newline="", encoding="utf8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def fmt(x):
    return f"{float(x):.12g}"


def subtract(x, y):
    return x[0] - y[1], x[1] - y[0]


def joint(*labels):
    """Enclose joint psi mass on a common grid for 1/x and all 1/(qx)."""
    labels = (Q(1),) + labels
    grid = lcm(*(r.denominator for r in labels))
    start = max(int(grid*r) for r in labels)
    lo = hi = Q()
    for j in range(start, (win.N+1)*grid):
        divisor = 1
        for r in labels:
            a, d = r.numerator, r.denominator
            k = (j*d)//(grid*a)
            L = win.lc[k]
            divisor = lcm(divisor, d*(L//gcd(L, a)))
        u, v = win.log_box(j, j+1)
        lo += Q(u, win.D*divisor)
        hi += Q(v, win.D*divisor)
    # The identity shell j>N contributes <= 2^(1-N) before normalization.
    return lo/win.Z[1], (hi+Q(1, 2**(win.N-1)))/win.Z[0]


def arithmetic():
    b = Q(3, 2)
    h, m, _ = win.mass(b)
    h3, m3, _ = win.mass(b*b)
    hj, mj, _ = win.mass(b, 1/b)
    m3j = win.mass(b*b, 1/(b*b))[1]
    for q, ref in [((b,), m), ((b, 1/b), mj), ((b*b, 1/(b*b)), m3j)]:
        a = joint(*q)
        check(max(ref[0], a[0]) <= min(ref[1], a[1]), "grid vs shell enclosure")
    triple = joint(b, 1/b, 1/b**2)
    p = subtract(mj, triple)
    fraction = (p[0]/m[1], p[1]/m[0])
    check(Q("0.16999910") < fraction[0] < fraction[1] < Q("0.16999911"),
          "remote component share")
    a1 = [Q(12, 25)*v for v in subtract(m, mj)]
    a3 = [Q(12, 25)*v for v in subtract(m3, m3j)]
    d1 = [v/3 for v in m]
    d2 = [2*v for v in subtract(h, hj)]  # magnitude
    lam = [h[i]**2*h3[i] for i in range(2)]
    k = [lam[i]**2*a3[i]**2*d1[i]*d2[i] for i in range(2)]
    full = [a1[i]*k[i] for i in range(2)]
    edge = [full[i]*fraction[i] for i in range(2)]
    check(Q("6.18189e-9") < k[0] < k[1] < Q("6.18190e-9"), "operator coefficient")
    check(Q("9.75298e-10") < full[0] < full[1] < Q("9.75300e-10"), "whole reply")
    check(Q("1.65799e-10") < edge[0] < edge[1] < Q("1.65800e-10"), "second edge")
    check(a1[0] > Q("0.157767"), "direct contrast")
    active = [a1[i]/Q(12,25)/m[1-i] for i in range(2)]
    check(Q("0.80830979") < active[0] < active[1] < Q("0.80830980"), "writer share")
    rows = []
    for label, pair in [
        ("mu_b", m), ("two_domains", mj), ("three_domains", triple),
        ("second_edge", p), ("share", fraction), ("a1", a1), ("a3", a3),
        ("D1", d1), ("abs_D2", d2), ("lambda", lam), ("abs_k", k),
        ("whole_leading", full), ("second_leading", edge), ("writer_share", active)
    ]:
        low, high = pair
        scale = 10**23
        rows.append([label, (low*scale)//1, -((-high*scale)//1), fmt((low+high)/2)])
    tabulate("weights", "quantity lower_times_1e23 upper_times_1e23 midpoint", rows)
    print("Certified the three-domain mass by a common rational grid.")
    print("The second edge carries between 0.16999910 and 0.16999911 of the leading reply.")

    # Sum the norm majorant and add the tail 1/(V^3 B^2).
    norm = Q()
    for a in range(2, win.B+1):
        for d in range(1, a):
            if gcd(a, d) == 1:
                r = Q(a, d)
                norm += 2*win.mass(r)[0][1]**2*win.mass(r*r)[0][1]
    M = Q("0.027")
    omega = Q("0.406")
    check(norm + 1/(win.V[0]**3*win.B**2) < M, "interaction norm")
    check(Q(win.log_box(2, 3)[1], win.D) < omega, "frequency")

    rows, matched = [], []
    for t in map(Q, ["0.0005", "0.001", "0.002", "0.004", "0.006", "0.01", "0.02", "0.03", "0.05"]):
        z = 2*M*t
        B = z*z/2/(1-z/3)
        # R_Y <= a3 B/4 and R_Phi on the two grades <= a3 B.
        def error(D):
            return a3[1]**2*B*(lam[1]*t*(1+D/2)+B/4)
        eps = error(d1[1])/(k[0]*t*t)
        phase = 1-2*(omega*t)**2  # lower bound on real part and modulus
        locality = phase/4-eps
        lower = full[0]*phase*t*t - 4*a1[1]*error(d1[1])
        piece = edge[0]*phase*t*t - 4*a1[1]*error(p[1]/3)
        rest = (full[0]*(1-active[1])*phase*t*t
                - 4*a1[1]*error((m[1]-a1[0]/Q(12,25))/3))
        upper = full[1]*t*t + 4*a1[1]*error(d1[1])
        werr = 4*a1[1]*error(a1[1]/Q(12,25)/3)
        wmin = full[0]*active[0]*phase*t*t - werr
        wmax = full[1]*active[1]*t*t + werr
        if wmin > 0:
            matched.append([fmt(x) for x in (t, lower, upper, wmin, wmax, lower/wmax, upper/wmin)])
        if t == Q("0.002"):
            check(wmin > Q("3.01e-15") and lower/wmax > Q("1.14") and upper/wmin < Q("1.34"),
                  "binary reply simulation")
            check(rest > Q("6.12e-16") and phase/2-eps > Q("0.4911"), "exterior contribution")
            check(eps < Q("0.0088") and locality > Q("0.2411"), "normalized spread")
            check(lower > Q("3.76e-15") and piece > Q("5.2e-16"), "finite probabilities")
        rows.append([fmt(x) for x in (t, eps, locality, lower, piece, rest, phase/2-eps)])
    tabulate("reply", "leg relative_error distance_lower whole_lower second_lower tail_lower parity_distance", rows)
    tabulate("matched", "leg total_lower total_upper writer_lower writer_upper gain_lower gain_upper", matched)
    print("Writer share in (0.80830979, 0.80830980). Gain at 0.002 in (1.14, 1.34).")
    print("At 0.002 the normalized distance exceeds 0.2411 for the second step and 0.4911 for parity.")
    print("Absolute sign contrasts exceed 3.76e-15 for the full reply and 5.2e-16 for its second edge.")



def graph_check():
    """Use several overlapping paths. Matrix weights are for this example only."""
    import numpy as np
    from scipy.linalg import expm

    labels = tuple(map(Q, ("1", "3/2", "9/4", "27/8", "2", "3")))
    n = len(labels)
    I = np.eye(n)
    b = Q(3, 2)
    marks = sorted({a/d for a in labels for d in labels if a > d})

    def shift(r):
        return np.array([[float(y == r*x) for x in labels] for y in labels])

    def weight(r):
        return (shift(r).sum()/n)**3

    def product(a, y, z):
        return np.kron(a, np.kron(y, z))

    def state(power):
        p = np.array([float(x**(-power)) for x in labels])
        return np.diag(p/p.sum())

    def norm(x):
        return np.linalg.norm(x, 2)

    X, Y, Z = [state(i) for i in (1, 0, 2)]
    w = shift(b)
    p = w.T@w
    q = w@w.T
    e = p@(I-q)
    T = w@e
    f = T@T.T
    H = w@f
    C = (w+w.T)/4
    C2 = (H+H.T)/4
    check(norm(H) == 1 and norm(H@H) == 0, "second step")
    # The third arm labels are squared, so its b^(-2) arrow has matrix w.T.
    G = sum(weight(r)*product(shift(r), shift(r), shift(r).T) for r in marks)
    G += G.T.copy()
    K = np.diag(np.log(np.diag(product(X, Y, Z))))
    R = np.diag(-np.log(np.array(labels, dtype=float)))
    check(norm(K@G-G@K+product(R, I, I)@G-G@product(R, I, I)) < 1e-13,
          "modular detuning")

    def prepare(r, sign):
        A = 0.6*e + sign*0.8*T
        return A@r@A.T+(I-e)@r@(I-e)

    bias = w@Y@w.T+(I-p)@Y@(I-p)
    third = prepare(Z, 1)
    delta = prepare(X, 1)-prepare(X, -1)
    a1 = 0.48*np.trace(X@e)
    a3 = 0.48*np.trace(Z@e)
    D1 = np.trace(X@(p-q))
    D2 = np.trace(bias@(p-q))
    k = weight(b)**2*a3**2*D1*D2
    share = np.trace(X@f@p)/np.trace(X@p)
    check(k < 0 and 0 < share < 1, "finite return coefficients")
    check(abs(np.trace(delta@C)-a1) < 1e-14, "direct sign")
    check(abs(np.trace(delta@C2)) < 1e-14, "hidden from direct sign")

    # The two operator slices independently of the input state on arm one.
    def second(op):
        return np.einsum('da,fc,abcdef->be', X, third, op.reshape((n,)*6))

    def first(op):
        return np.einsum('eb,fc,abcdef->ad', bias, third, op.reshape((n,)*6))

    def ad(h, op):
        return 1j*(h@op-op@h)

    for read, fraction in [(C, 1), (C2, share)]:
        first_step = second(ad(K+G, product(read, I, I)))
        both = first(ad(K+G, product(I, first_step, I)))
        check(norm(both-k*fraction*C) < 1e-14, "operator coefficient")

    rows = []
    writer = (T+T.T)/4
    matched = []
    for t in (.002, .01, .08, .5, 2., 10., 40.):
        u = expm(1j*t*(K+G))
        v = u.conj().T

        def reduced(read):
            mid = second(u@product(read, I, I)@v)
            final = first(u@product(I, mid, I)@v)
            for op in (mid, final):
                check(norm(op*(1-w-w.T)) < 2e-13, "only b and inverse b")
                check(norm(op-op.conj().T) < 2e-13, "self-adjoint effect")
            return final

        full, edge = reduced(C), reduced(C2)
        own = reduced(writer)
        mean = (prepare(X, 1)+prepare(X, -1))/2
        check(abs(np.trace(mean@full))+abs(np.trace(mean@own)) < 1e-12, "centered mean")
        if t < 1.:
            gain = (np.trace(delta@full)/np.trace(delta@own)).real
            check(0 < gain < 2, "matched gain")
            for sign in (1, -1):
                check(abs(np.trace(prepare(X, sign)@(full-gain*own))) < 1e-12, "both signs")
            matched.append([fmt(x) for x in (t, gain, norm(C-gain*writer))])
        # Compare with the completely independent forward density update.
        after_one = v@product(delta, bias, third)@u
        middle = np.einsum('abcaec->be', after_one.reshape((n,)*6))
        after_two = v@product(X, middle, third)@u
        for read, op in [(C, full), (C2, edge)]:
            check(abs(np.trace(after_two@product(read, I, I))-np.trace(delta@op)) < 2e-13,
                  "forward and backward agree")
        omega = np.log(float(b))
        z = np.exp(1j*t*omega)*np.sinc(t*omega/(2*np.pi))**2
        pred = (z*w.T+z.conjugate()*w)/4
        err = norm(full/(k*t**2)-pred)
        if t <= .01:
            check(err < 1e-4 and norm(edge/(k*t**2)-share*C) < .002, "operator limit")
        if t == .002:
            # In this test the sign of the imaginary coefficient distinguishes the phases.
            check(err < norm(pred-pred.conjugate())/5, "phase orientation")
        rows.append([fmt(x) for x in (t, norm(full), err, np.trace(delta@full).real,
                                      np.trace(delta@edge).real, norm(full*(1-w-w.T)))])
    tabulate("simulation", "leg gain effect_difference", matched)
    tabulate("matrix", "leg norm normalized_remainder contrast edge leakage", rows)
    print(f"Checked two signed grades and both operator coefficients on {n**3} states.")
    print("Forward reset and backward effect agree at seven durations.")

    # An anticommuting pair in one independent factor. A qubit suffices here.
    eye = np.eye(2)
    zz, xx = np.diag([1., -1.]), np.array([[0., 1.], [1., 0.]])
    S = e+f
    U = np.kron(S, zz)+np.kron(I-S, eye)
    ext = np.kron(I, xx)

    def image(op):
        return U@np.kron(op, eye)@U

    check(norm(image(T)-np.kron(T, eye)) < 1e-14, "writer fixed")
    check(norm(image(C)-np.kron(C-C2, eye)-np.kron(C2, zz)) < 1e-14, "read decomposition")
    check(abs(norm(ext@image(C)-image(C)@ext)-.5) < 1e-14, "commutator")
    check(abs(norm(image(C)-np.kron(C-C2, eye))-.25) < 1e-14, "sharp upper bound")
    for j in (0, 1):
        for sign in (-1, 1):
            state1 = prepare(X, sign)
            extra = np.diag([j, 1-j])
            for a in (w, T, e, C, f):
                check(abs(np.trace(np.kron(state1, extra)@image(a))-np.trace(state1@a)) < 1e-14,
                      "controlled placement preserves preparations")
    print("The writer is fixed, the read commutator has norm 1/2 and the distance is 1/4.")


def layers():
    """Uniform in time bounds for the actual prepared normal states."""
    from math import sqrt, pi, cos
    N = win.N
    V, Z = win.V, win.Z
    # Integral of dx/x^2 on each shell is one.
    shell = sum(Q(1, win.lc[j]) for j in range(1, N+1))
    tail = Q(N+3, 2**N)
    d2 = V[1]*(shell+tail)/Z[0]**2
    bound = 16*d2**2
    check(d2 < Q("1.14801") and bound < Q("21.087"), "uniform density bound")
    rows = []
    for n in range(1, 14):
        k = Q(3, 2)**n
        j = int(k)
        L = lcm(*range(1, j+1))
        h = min(Q(1, 3**n), 1/(k*L))/V[0]
        err2 = bound**2*h/8
        if n == 11:
            check(err2 < Q("3.64e-19")**2, "eleven layers")
        err = sqrt(float(err2))
        rows.append([n, j, L, fmt(h), fmt(min(1, err)), fmt(min(2, 2*err))])
    tabulate("layers", "layers depth lcm trace_upper one_probability two_sign_contrast", rows)
    print("Eleven layers give per-probability error below 3.64e-19 for the reset preparations.")

    # Finite chain spectra and the parity that fixes every available edge.
    import numpy as np
    rows = []
    for n in (1, 4, 11):
        for sites in (2, 5, 16, 64, 128):
            dim = sites+n
            w = np.eye(dim, k=-1)
            f = np.diag([int(j < n) for j in range(dim)])
            short = w@f
            z = np.diag([(-1)**max(0, j-n) for j in range(dim)])
            tail = w-short
            check(np.array_equal(z@w@z, short-tail), "parity on all later steps")
            dist = np.linalg.eigvalsh((tail+tail.T)/4)[-1]
            check(abs(dist-cos(pi/(sites+1))/2) < 1e-13, "finite chain spectrum")
            rows.append([n, sites, fmt(dist), fmt(2*dist)])
    tabulate("parity", "stored_steps remaining_sites norm_gap commutator", rows)
    print("Parity flips the omitted tail and fixes every retained step on 15 matrix chains.")


def scale_test():
    """Check constants and the distinction between fixed and moving widths."""
    from math import sqrt, pi, log
    from scipy.integrate import quad
    e = float((win.mass(Q(3, 2))[1][0]-win.mass(Q(3, 2), Q(2, 3))[1][1]))
    slope = (1+2/3)/(2*pi)
    cut = sqrt(2/slope)
    a = quad(lambda p: slope*p, 0, cut)[0]
    m = quad(lambda p: slope*p*p, 0, cut)[0]
    check(abs(a-1) < 1.e-13 and abs(m-2*cut/3) < 1.e-13, "first-moment estimate")
    # A rational lower certificate for the mean energy of the sign inputs.
    elo = win.mass(Q(3,2))[1][0]-win.mass(Q(3,2),Q(2,3))[1][1]
    check((elo*Q(16,25)*Q(4,3))**2*Q("3.14159")*Q(3,5)>Q("0.38507")**2,
          "mean energy certificate")
    rows = []
    for h in (1/4, 1/8, 1/16, 1/64, 1/256, 1/1024):
        ell = 2*h
        width = log((1+h)/(1-h))
        rows.append([fmt(a) for a in (h, width, 1/(3*width), e*.64*m/ell,
                                      4*(1-h)-(1+h), 4*(1+h)-(1-h))])
    tabulate("scale", "half_width log_width modular_deviation_mean null_energy separation enclosing_width", rows)
    print("Verified the spectral mass estimate and a mean energy-width floor above 0.38507.")


def sign_check():
    """Check square invariance, including valuation changes, on both units."""
    def leading_sign(r):
        a, d = r.numerator, r.denominator
        while a % 3 == 0:
            a //= 3
        while d % 3 == 0:
            d //= 3
        return 1 if a % 3 == d % 3 else -1

    total = 0
    for a in range(2, 33):
        for d in range(1, a):
            if gcd(a,d) > 1:
                continue
            q = Q(a, d)
            for v in range(5):
                for u in (1, 2):
                    y = Q(u*3**v)
                    check(leading_sign(y*q) == leading_sign(y)*leading_sign(q), "multiplicativity")
                    check(leading_sign(y/(q*q)) == leading_sign(y), "backward square")
                    check(leading_sign(y*q*q) == leading_sign(y), "forward square")
                    total += 1
    print(f"Third-arm sign is fixed by the square action on {total} rational tests.")


if __name__ == "__main__":
    arithmetic()
    graph_check()
    layers()
    scale_test()
    sign_check()
