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


if __name__ == "__main__":
    directions()
    finite_channels()
