"""Full first ratio-two edge. Uses the directed primitives of the direction study."""
import cmath
import csv
import math
import sys
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "direction"))
from arithmetic import BASE, LCM, MASS, Q, SCALE, coupling, primitive, show

if not __debug__:
    raise SystemExit("Assertions are required.")


def axis(i, subdivisions):
    # All changes of floor(w) and floor(w/d) lie on this mesh for d=2 or 1/4.
    d = Q[i]
    a, b = d.numerator, d.denominator
    start = max(d, F(1))
    assert subdivisions % 4 == 0
    for j in range(int(start*subdivisions), 14*subdivisions):
        x, y = F(j, subdivisions), F(j+1, subdivisions)
        L = LCM[int(x/d)]
        index = math.lcm(LCM[int(x)], b*(L//math.gcd(a, L)))
        lhs, rhs = primitive(x, i != 1), primitive(y, i != 1)
        # Lower mass in SCALE units. Pass the right interval endpoint.
        yield y, max(0, (rhs[0]-lhs[1])//index)


def forbidden(i, threshold, subdivisions):
    # Initial lower coordinates of the reflected record.
    # To exclude the possible predecessor, intersect w3<4 on the region counted.
    free = 3-i
    free_total = sum(m for y, m in axis(free, subdivisions) if free != 2 or y <= 4)
    first = list(axis(0, subdivisions))
    partial = [0]
    for _, mass in first:
        partial.append(partial[-1]+mass)
    count = 0
    last = len(first)
    for y, mass in axis(i, subdivisions):
        if i == 2 and y > 4:
            break
        while last and first[last-1][0]*y*y > threshold:
            last -= 1
        count += partial[last]*mass
    return F(count*free_total, SCALE**3)/BASE[1]


def interval_report():
    # Rectangle entirely in the first edge. The real part of the pulse phase is positive.
    totals = []
    for k, limit in enumerate([4, 4, F(5, 4)]):
        totals.append(sum(m for y, m in axis(k, 4) if y <= limit))
    fraction = F(math.prod(totals), SCALE**3)/BASE[1]
    log2_hi = F(primitive(F(2), True)[1], SCALE)
    phi_lo = fraction*(2-log2_hi**4/2)-1
    assert phi_lo > F(1, 5)
    print("Rectangle conditional mass above", show((fraction, fraction))[0])
    print("Real phase moment above", show((phi_lo, phi_lo))[0])
    print("Reference lower mass", *show(MASS))
    print("Pulse coupling", *show(coupling(F(2))))
    with open("obstruction.csv", "w", newline="", encoding="utf8") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["mesh_denominator", "upper_to_lower_one", "upper_to_lower_both",
                    "lower_to_upper_one", "lower_to_upper_both"])
        earlier = [F(1), F(1)]
        for n in (4, 8, 16, 32, 64, 128):
            # Reflected upper must have w2^2 w3>=8 in the current coordinates.
            # Reflected lower must have w1^2 w3>=16 in the current coordinates.
            bad = (forbidden(1, 64, n), forbidden(2, 16, n))
            caps = [1-z for z in bad]
            assert all(0 < x <= y for x, y in zip(caps, earlier))
            w.writerow([n]+[show((a, a), 13)[1] for x in caps for a in (x, x*x)])
            earlier = caps
        assert earlier[0]**2 < F("0.00054815") and earlier[1]**2 < F("0.000023343")


@lru_cache(None)
def phase_integral(d, back, state, angle, depth):
    # Numerical phase only. The nonvanishing proof uses interval_report.
    moves = (F(1), d, 1/d) if back else (F(1), d)
    start, stop = max(moves), depth*min(moves)
    points = sorted({start, stop} | {m*j for m in moves for j in range(1, depth)
                                    if start < m*j < stop})
    total = 0j
    power = complex(0 if state else -1, -angle)
    for left, right in zip(points, points[1:]):
        index = 1
        for move in moves:
            L = LCM[int(left/move)]
            index = math.lcm(index, move.denominator*(L//math.gcd(L, move.numerator)))
        val = (math.log(right/left) if not power else
               (complex(float(right))**power-complex(float(left))**power)/power)
        total += val/index
    return total


def parameters():
    for depth in (44, 56):
        moment = sum((-1)**back * math.prod(
            phase_integral(d, back, i != 1, angle, depth)
            for i, (d, angle) in enumerate(zip(Q, (math.log(2), -math.log(2), 0))))
                     for back in (False, True))
        phi = abs(moment)/float(sum(BASE)/2)
        if depth == 44:
            saved = phi
    assert abs(saved-phi) < 1e-10
    p = float(sum(MASS)/2)
    lam = float(sum(coupling(F(2)))/2)
    beta = lam**2*phi**2/2
    print("Numerical magnitude of phase moment", f"{phi:.12g}")
    print("Leading clock frequency beta", f"{beta:.12g}")
    print("Leading transfer time coefficient", f"{math.pi/(2*beta):.12g}")
    print("Single pair activation at zero", f"{4*p**2:.12g}")
    print("Three pairs at zero", f"{(4*p**2)**3:.12g}")
    print("One global comparison at zero", f"{20*(2*p*p)**3:.12g}")
    assert abs(phi-.9746988577) < 1e-9


if __name__ == "__main__":
    interval_report()
    parameters()
