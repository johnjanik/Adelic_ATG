"""Checks for timing-sector distinguishability. Run with assertions enabled.

All probability masses are for complete triples before any postselection.
Small complex shell integrals use exact rational endpoints and double precision.
"""
import argparse
import csv
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from math import exp, gcd, lcm, log, sqrt

import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise SystemExit("Run without -O to retain the assertions.")

results = {}


def check(label, value, target, tol=2e-11):
    error = float(np.max(np.abs(np.asarray(value)-target)))
    assert error < tol, (label, error, value, target)
    results[label] = max(results.get(label, 0), error)


def table(filename, columns, rows):
    with open(filename, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(columns.split())
        for row in rows:
            w.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x
                        for x in row])


@lru_cache(None)
def L(n):
    return lcm(*range(1, n+1))


@lru_cache(None)
def moment(cut, ratios, psi, k=0.0):
    """Integral of exp(i k log x) over simultaneous one-arm source domains.

    The reciprocal real variable w=1/x ranges over [1,cut+1).
    At a dilation d, the target depth is floor(w/d).
    """
    ratios = (Fr(1),) + tuple(ratios)
    low, high = max(ratios), Fr(cut+1)
    if low >= high:
        return 0j
    grid = sorted({low, high} | {
        d*j for d in ratios for j in range(1, int(high/d)+1)
        if low < d*j < high})
    total = 0j
    t = complex(0 if psi else -1, -k)
    for lo, hi in zip(grid, grid[1:]):
        idx = 1
        for d in ratios:
            a, b = d.numerator, d.denominator
            target = L(int(lo/d))
            idx = lcm(idx, b*(target//gcd(a, target)))
        width = log(float(hi/lo))
        val = width if t == 0 else np.exp(t*log(float(lo)))*np.expm1(t*width)/t
        total += val/idx
    return total


def edge(q, cut):
    """First edge of a q-chain. Subtract the intersection with predecessor cells."""
    k = log(float(q))

    def raw(d, back, psi, angle):
        return moment(cut, (d, 1/d) if back else (d,), psi, angle)/moment(cut, (), psi)

    def triple(back, angle):
        return (raw(q, back, True, angle)*raw(q, back, False, -angle)
                * raw(1/q**2, back, True, 0))

    total = triple(False, 0).real
    p = total-triple(True, 0).real
    phi = (triple(False, k)-triple(True, k))/p
    price = (raw(q, False, False, 0)**2*raw(q**2, False, False, 0)).real
    return total, p, phi, price


def preparation_data():
    rows = []

    def record(label, q, p, char, lam):
        A = 4*q*q*p**4
        c = ((q-1)*lam*abs(char))**2/(4*q)
        b = (p*(q-1)*lam)**2
        rows.append([label, q, p, abs(char), lam, A, c, 4*c*c, b])

    for q in (Fr(3, 2), Fr(2), Fr(4, 3)):
        t, p, char, lam = edge(q, 64)
        check("arithmetic convergence", edge(q, 48), (t, p, char, lam), 3e-13)
        assert 0 < p <= t and 0 < abs(char) <= 1
        if q == Fr(3, 2):
            assert 0.00626382 < t < 0.00626383 and 0.0056134598 < lam < 0.0056134600
        record("first_"+str(q), float(q), p, char, lam)

    # Compare with the narrower ratio-two cell of the earlier routing study.
    V, Z = [moment(64, (), psi).real for psi in (False, True)]
    k, width = log(2), log(1.5)
    char = (np.expm1(1j*k*width)/(1j*k*width)
            * np.expm1((1-1j*k)*width)/(0.5*(1-1j*k)))
    mass = width/(2*Z)/(12*V)*sum(log(1+1/j)/L(j) for j in range(4, 9))/(4*Z)
    assert 0.00018430672121 < mass < 0.00018430672122
    record("routing_2", 2.0, mass, char, edge(Fr(2), 64)[3])
    table("arithmetic.csv", "edge q p abs_phi lambda activation c2 entropy4 collective_b", rows)
    return rows
