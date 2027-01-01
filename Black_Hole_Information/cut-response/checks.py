"""Direction tests in the product current model and arithmetic window.

From this directory run OPENBLAS_NUM_THREADS=1 python3 -B checks.py.
The enclosures use integer and rational arithmetic. Finite models are diagnostics.
"""
import csv
from fractions import Fraction as Q
from math import gcd, ceil, log, exp
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "fronts"))
import check_fronts as win

b = Q(3, 2)
M, L, S = Q(".027"), Q("2.7e-6"), Q("7.27e-5")
lo, hi = Q(".40546"), Q(".40547")


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def table(name, columns, rows):
    with open(name+".csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


def fmt(x):
    return f"{float(x):.12g}"


def log_bounds(a, d):
    x, y = win.log_box(d, a)
    return Q(x, win.D), Q(y, win.D)


def directions():
    # 3.14159 < pi.  One trace event and two arithmetic events.
    rows = []
    for arm, law, index in [(1, "psi", 1), (2, "tau", 0), (3, "psi", 1)]:
        p, pmax = win.mass(Q(2))[index]
        direct = 1-Q(1, 2)/win.V[0] if index == 0 else 1-log_bounds(2, 1)[1]/win.Z[0]
        require(abs(direct-p)<Q("1e-16") and pmax<Q(1, 2), "doubling event")
        v = p*(1-p)
        for distance in [2, 3, 4, 8, 16]:
            gamma = log_bounds(distance**2, distance**2-1)[1]/Q("3.14159")
            gap = 2*(1-gamma)*v
            joint = gap/4
            require(gap>Q(".256") and joint>Q(".064"), "local support")
            if index:
                require(gap>Q(".369"), "arithmetic support")
            # With the pure-arm promise one hit is conclusive in the ideal model.
            n = 1
            while 3*(1-gap)**n >= Q(".05"):
                n += 1
            rows.append([arm,law,distance,*map(fmt,(p,v,gamma,gap,joint)),n])
    table("directions","arm law widths p variance gamma pure_floor either_floor trials_3_active",rows)
    print("Doubling mismatch above .369 on psi or .256 on tau at two widths.")
    print("An arbitrary rectangular placement gives a larger-axis mismatch above .064.")


def finite_channels():
    # Cross covariance between real waves in separated translates of a width-one interval.
    # gamma_cap below controls the absolute error on the half-mismatch, not a commutator.
    rows = []
    for m in (1,3,12,48,192):
        for d in (4,8,16,32,64,128,256,512):
            rho = 4*m/(Q("3.14159")**2*(d-1)**2)
            z = Q("7.39")*rho
            error = min(Q(1),rho+z**2/(1-z)) if z<1 else Q(1)
            rows.append([m,d,fmt(rho),fmt(error)])
            if (m,d)==(3,16):
                require(error<Q(".0071"),"finite channels")
    table("channels","currents widths rho_cap half_error",rows)
    print("Three translated currents at 16 widths give half-mismatch error below .0071.")


def envelopes():
    """Enclose the inverse-symmetric weight majorants used by the unitary series."""
    weights = {}
    for n in range(2, 33):
        for d in range(1, n):
            if gcd(n, d) != 1:
                continue
            r = Q(n,d)
            x = win.mass(r)[0][1]**2*win.mass(r*r)[0][1]
            weights[r] = weights[1/r] = x
    V = win.V[0]
    mass = sum(weights.values())+1/(V**3*32**2)
    omitted = 1/(V**3*33**4)
    square = sum(x*x for x in weights.values()) + mass*omitted
    paired = sum(x*weights.get(b/r,0) for r,x in weights.items())+2*mass*omitted
    require(len(weights)==646 and mass<M and square<S and paired<L,"unitary envelopes")
    require(lo < log_bounds(3,2)[0] < log_bounds(3,2)[1] < hi, "log frequency")
    print("Signed sums bounded with all paths, including the rational tail beyond 32.")


def sinc_lower(t):
    x = t*hi/2
    require(0<x<2, "sinc interval")
    return 1-x*x/6+x**4/120-x**6/5040


def transfer():
    """Probability of a monotone position change from the unassisted unitary."""
    envelopes()
    h,m,k = [pair[0] for pair in win.mass(b)]
    h3,m3,k3 = [pair[0] for pair in win.mass(b*b)]
    k2 = 1/(12*win.V[1])
    lam = h*h*h3
    pref = [(b-1)*a/(b*b) for a in (k*h*m3,m*k2*m3,m*h*k3)]
    rows = []
    for kind in ["K","G"]:
        for t in map(Q, [".01",".1",".5","1","2","4","6","7","7.75","8"]):
            # Lower bound on |amplitude|/t, valid on the entire source, up to time t.
            loss = L*t/2+S*M*t*t/(6*(1-M*t/4))
            main = lam*(sinc_lower(t) if kind=="K" else 1)
            net = main-loss
            lower = [x*net**2 for x in pref]
            require(net>0 and min(lower)>Q("1.4e-8"), "uniform short-time transfer")
            if t<=1:
                require(all(x>Q(y)*Q("1e-8") for x,y in zip(lower,("4.98","4.52","9.05"))),
                        "unit-time movement")
            if t==8:
                require(min(lower)*64>Q("1e-6"), "common finite pulse")
            rows.append([kind,fmt(t),fmt(main),fmt(loss),*(fmt(x*t*t) for x in lower)])
    table("transfer","generator time leading_rate error_rate arm1 arm2 arm3",rows)
    print("One interacting clock pulse moves the three half-window probabilities by (+,+,-).")
    print("The magnitude on every arm exceeds 1e-6 at t=8, uniformly in the cutoff.")


def flips():
    """Write B, test X, repeat B. For projections the flip is twice the commutator square."""
    h,m,k = [pair[0] for pair in win.mass(b)]
    h3,m3,k3 = [pair[0] for pair in win.mass(b*b)]
    lam = h*h*h3
    full = (m,h,m3/b**2)
    cross = (k,1/(12*win.V[1]),k3/b**2)
    rows = []
    for t in map(Q, (".01",".1",".5","1","2","4","6","7","7.75","8")):
        # A norm estimate per directed degree after one insertion.
        error = 2*L*t+Q(4,3)*S*M*t*t/(1-M*t/2)
        rate = lam*sinc_lower(t)-error
        require(rate>0, "commutator main term")
        for i in range(3):
            for j in range(i,3):
                mass = Q(1)
                for k in range(3):
                    mass *= cross[k] if k in (i,j) else full[k]
                floor = 2*(1+b)*mass*rate**2
                require(floor>Q("7.8e-8"), "eight-unit range")
                if t<=1:
                    require(floor>Q("2.3e-7"), "unit range")
                if t==8:
                    require(floor*t*t>Q("5e-6"), "common flip probability")
                rows.append([fmt(t),i+1,j+1,fmt(mass),fmt(rate),fmt(floor),
                             fmt(floor*t*t),fmt(floor*t*t/2)])
    table("flips","time read repeat crossing rate per_t2 flip mismatch",rows)
    print("All pairs of position events: flip estimates at unit duration and at eight.")


if __name__ == "__main__":
    directions()
    finite_channels()
    transfer()
    flips()
