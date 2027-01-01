"""Score the blind prediction, then run secondary sensitivity checks."""
import csv
from dataclasses import replace
from math import pi
import numpy as np
from scipy.integrate import quad_vec

from pulses import density, spectrum
from receiver import Settings, labels, correlations, relative_entropy, curvature, score


def save(name, fields, rows):
    with open(name+".csv", "w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow([f"{x:.12g}" if isinstance(x, (float, np.floating)) else x for x in row])


def reference(a):
    # Independent spatial stress integrals. This function only runs on the grading side.
    def integrand(t):
        v = np.exp(t)
        return np.array([1., v])*v*density(v)
    tail, _ = quad_vec(integrand, np.log(a[-1]), 24., epsabs=1.e-13)
    segments = [quad_vec(integrand, l, r, epsabs=1.e-13)[0]
                for l, r in zip(np.log(a[:-1]), np.log(a[1:]))]
    area, moment = np.cumsum(np.vstack([segments, tail])[::-1], axis=0)[::-1].T
    return 2*pi*(moment-a*area)


def primary():
    results = np.genfromtxt("prediction.csv", names=True, delimiter=",")
    a, d = results["cut"], results["entropy_nats"]
    x = a[1:-1]
    prediction = results["predicted_density"][1:-1]
    # Verify alignment with the original records before grading the file on disk.
    with np.load("records.npz", allow_pickle=False) as saved:
        ae, c, m = saved["cuts"], saved["vacuum"], saved["means"]
        de = relative_entropy(c, m, float(saved["noise"]))
    np.testing.assert_allclose(a, ae, atol=1e-13, rtol=1e-14)
    np.testing.assert_allclose(d, de, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(prediction, curvature(ae, de), rtol=1e-7, atol=5e-8)
    exact = density(x)
    cost = reference(a)
    stencil = curvature(a, cost)
    weights = .5*(a[2:]-a[:-2])
    error = score(a, prediction, density)
    save("grading", "cut prediction reference error reference_stencil D_estimate D_reference",
         zip(x, prediction, exact, prediction-exact, stencil, d[1:-1], cost[1:-1]))
    print(f"Primary weighted L1 error {100*error:.6f}%   Target < 5%")
    print(f"Reconstructed and analytic weighted totals {prediction@weights:.8f} {exact@weights:.8f}")
    print(f"Negative estimates {sum(prediction<0)}/{len(x)}, minimum {prediction.min():.9g}")
    print(f"Peak location, estimated and true grid values {x[prediction.argmax()]:.8g} {x[exact.argmax()]:.8g}")
    print(f"Maximum absolute entropy discrepancy {max(abs(d-cost)):.7g} nats")
    print(f"Same stencil on reference entropies {100*score(a,stencil,density):.6f}%")
    print(f"Input covariance condition number {np.linalg.cond(c.real):.5f}")
    return error


def sweep():
    base = Settings()
    rows = []
    def run(name, p, cached=None):
        a = p.cuts()
        if cached is None:
            k, w = labels(p.shells,p.bins)
            c, m = correlations(k,w,spectrum,a,p.probes,p.decay)
        else:
            c, m = cached
        cond = np.linalg.cond(c.real)
        if cond > 1e10:
            err, negatives = "ill-conditioned", ""
        else:
            d = relative_entropy(c,m,p.noise)
            e = curvature(a,d)
            err, negatives = score(a,e,density), int(np.sum(e < 0))
        rows.append((name,p.shells,p.bins,p.probes,p.noise,p.step,cond,err,negatives))
    with np.load("records.npz", allow_pickle=False) as saved:
        c,m = saved["vacuum"],saved["means"]
    run("primary",base,(c,m))
    for j in (64,128,256,512,1024,4096):
        run("octaves",replace(base,shells=j))
    for b in (1,2,4,16):
        run("bins",replace(base,bins=b))
    for n in (12,24,32,48):
        run("probes",replace(base,probes=n),(c[:n,:n],m[:n]))
    for eps in (1e-5,1e-7,1e-11):
        run("noise",replace(base,noise=eps),(c,m))
    for step in (.1,.05,.0125):
        run("step",replace(base,step=step))
    save("sensitivity","variation octaves bins probes noise log_step condition relative_L1 negatives",rows)
    print(f"{len(rows)} sensitivity settings including the primary run")


if __name__ == "__main__":
    error = primary()
    sweep()
    if error >= 0.05:
        raise ArithmeticError("Primary target missed")
