"""Right-exterior tests. No sampling of the stress spectrum is assumed."""
import csv
from math import log, pi
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre, entr, sici
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parent


def write(name, fields, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows([f"{value:.13g}" for value in row] for row in rows)


def stress(n):
    # Prior normalized bump pair. Locations -2 to -1 and 2 to 3, cuts 0,1.
    t, w = roots_legendre(n)
    x, y, weight = -1.5+t/2, 2.5+t/2, w/2
    f = np.exp(1-1/(1-t*t))
    fp = -4*t*f/(1-t*t)**2
    sep = y[:,None]-x[None,:]
    dright = -fp*((1/sep)@(weight*fp))
    dleft = fp*((1/sep.T)@(weight*fp))
    np.testing.assert_allclose(weight@(dleft+dright), 0., atol=2e-14)
    # Each smooth right test equals 2 pi on the whole right support.
    local = 2*pi*weight@dright
    two_cuts = 2*pi*((weight*y)@dright - (weight*(y-1))@dright)
    parts = 4*pi*(weight*f)@(1/sep**3)@(weight*f)
    np.testing.assert_allclose([two_cuts, parts], local, atol=1e-12, rtol=0.)
    return local


def capacities():
    # Thresholds for the trace distances at the TWO outputs of arbitrary
    # channels applied to m iid copies. One bit of compensation for every t.
    energy = log(2)/(2*pi)
    rows = []
    for j in range(1, 22):
        t = 2.**(-j)
        for copies in (1, 2, 8):
            dist = -np.expm1(copies*np.log1p(-t))
            binary = entr(dist)+entr(1-dist)
            # d = 2^16 per endpoint. Clamp at the maximum of the Fannes curve.
            d = 2**16
            r = min(dist, 1-1/d)
            bound = 2*(entr(r)+entr(1-r)+r*log(d-1))/log(2.)
            # h2(dist) + dist log d works for dist <= 1/2 and any d>=2.
            need = max(0., (.5-binary/log(2.))/dist) if dist <= .5 else 0.
            target = 2*pi*t*(energy/t)/log(2.)
            assert abs(target-1.) < 1e-14
            rows.append((t,copies,energy/t,dist,target,bound,max(0.,target-bound),need))
    assert rows[-1][6] > .999
    return rows


def ultraviolet():
    # Universal two-kink contribution alone, with unit cut separation.
    data = []
    for limit in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
        analytic = (np.euler_gamma+log(limit)-sici(limit)[1])/6
        val = quad(lambda p: 2*np.sin(p/2)**2/p/6,0.,limit,
                   limit=1500,epsabs=1e-11,epsrel=1e-11)[0]
        assert abs(val-analytic) < 1e-11
        data.append((limit,val,analytic,val-log(limit)/6))
    return data


if __name__=="__main__":
    slope = stress(384)
    np.testing.assert_allclose(slope, stress(192), rtol=1e-11)
    print(f"Signed shear slope, right test and both cuts {slope:.12g} nats")
    data = capacities()
    write("capacity.csv","t copies branch_energy distance_upper target_bits "
          "response_upper_bits error_lower_bits log2_dimension_lower", data)
    for t,m,_,_,_,upper,_,need in data:
        if m==1 and t in (1/256, 1/1024, 1/65536):
            print(f"t={t:.9g}, 16 bits per endpoint allow <= {upper:.9f} bits. "
                  f"Exact equality requires log2 d >= {need:.6f}.")
    uv = ultraviolet()
    write("variance.csv", "cutoff integral closed_form intercept", uv)
    print("Two-kink variance slope near 4096 = %.10f, asymptotic 1/6" %
          ((uv[-1][1]-uv[-2][1])/log(2.)))
