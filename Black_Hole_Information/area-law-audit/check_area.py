"""Numerical audit of the leading area law at Adelic_ATG 8a1a38a.

Run python3 -B check_area.py /path/to/Adelic_ATG with NumPy installed.
All entropies below are dimensionless (natural log) unless labelled bits.
The black hole formulas are external benchmarks, not outputs of ATG.
"""
from pathlib import Path
from math import comb, exp, fsum, isclose, log, pi, sqrt
import sys
import numpy as np

repo = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd()
bhi = repo / "Black_Hole_Information"
sys.path[:0] = [str(bhi / "visibility"), str(bhi / "stability"),
                str(bhi / "sufficiency"), str(repo / "atg" / "bekenstein")]
import bekenstein as bh
import stability
import sufficiency
import visibility


def close(x, y, tol=1e-9):
    if not isclose(x, y, rel_tol=tol, abs_tol=tol):
        raise ArithmeticError((x, y))


def area_tests():
    print("External Schwarzschild benchmark and the proposed conversion")
    t = 2.0**-20
    bh_bits = 4 * pi / log(2)
    fitted_unit = sqrt(log(2)/(2*pi)) / t
    close(bh_bits, bh.BH)
    close(fitted_unit, bh.match())
    print("Bits per squared Planck energy", bh_bits)
    print("Bits per squared ATG energy (one flip)", 2 / t**2)
    print("ATG / BH if U = E_P", 2 / (t**2 * bh_bits))
    print("Fitted U / E_P", fitted_unit)
    close(2 / ((t/2)**2 * bh_bits * fitted_unit**2), 4)
    print("Kerr area relative to Schwarzschild at fixed mass")
    for spin in (0, 0.6, 0.8, 0.96):
        r = 1 + sqrt(1 - spin**2)
        ratio = (r*r + spin*spin)/4
        close(ratio, r/2)
        print(spin, ratio)
    print("Finite example, k=10", bh.counts(10), "labels", bh.area_increase(10), "fitted bits")


def probe_tests():
    g = sufficiency.GAMMA
    close(g, stability.GAMMA)
    close(g, visibility.GAMMA)
    p = (1-g)/2
    slope = -p*log(p)-(1-p)*log(1-p)
    offset = log(2*g/(1+g))-p*p/g*log((1+g)/(1-g))
    print("Probe gamma, p", g, p)
    print("Limiting nats / record", slope)
    print("Limiting bits / record", slope/log(2))
    print("Required area / record in Planck units", 4*slope)
    print("Predicted constant term in nats", offset)
    print("q, S, S/q, S - q*h(p), residual after subtracting constant")
    for q in [5, 7, 9, 11, 31, 127, 511, 2047, 8191, 32767, 131071, 524287]:
        spectrum = stability.spectral(q)
        probs = [exp(a+b) for a,b in spectrum]
        normalizer = fsum(probs)
        close(normalizer, 1, 2e-8)
        entropy = stability.logchoose(q,q//2) - fsum(
            w*b for w,(_,b) in zip(probs,spectrum))/normalizer
        adj = fsum(w*i*(q+1-i) for i,w in enumerate(probs))/normalizer
        close(adj, (q*q-1)*p*(1-p))
        if q <= 127:
            independent = log(comb(q,q//2))-sufficiency.information(q+1)
            close(entropy, independent)
        if q <= 11:
            omega = visibility.data(q)[1]
            ev = np.linalg.eigvalsh(omega)
            close(entropy, -ev @ np.log(ev))
        print(q, *(f"{z:.9f}" for z in (entropy,entropy/q,entropy-q*slope,
                                        entropy-q*slope-offset)))
    close(entropy-q*slope, offset, 3e-5)
    print("Finite checks passed. The limits use the analytic arguments.")


if __name__ == "__main__":
    area_tests()
    probe_tests()
