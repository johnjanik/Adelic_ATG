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
    check(a1[0] > Q("0.157767") and a1[0]**2/8 > Q("0.003111"), "energy floor")
    rows = []
    for label, pair in [
        ("mu_b", m), ("two_domains", mj), ("three_domains", triple),
        ("second_edge", p), ("share", fraction), ("a1", a1), ("a3", a3),
        ("D1", d1), ("abs_D2", d2), ("lambda", lam), ("abs_k", k),
        ("whole_leading", full), ("second_leading", edge), ("energy_floor", [x*x/8 for x in a1])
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

    rows = []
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
        if t == Q("0.002"):
            check(eps < Q("0.0088") and locality > Q("0.2411"), "normalized spread")
            check(lower > Q("3.76e-15") and piece > Q("5.2e-16"), "finite probabilities")
        rows.append([fmt(x) for x in (t, eps, locality, lower, piece)])
    tabulate("reply", "leg relative_error distance_lower whole_lower second_lower", rows)
    print("At 0.002 the normalized norm gap exceeds 0.2411.")
    print("Absolute sign contrasts exceed 3.76e-15 for the full reply and 5.2e-16 for its second edge.")
    return a1, d1


if __name__ == "__main__":
    arithmetic()
