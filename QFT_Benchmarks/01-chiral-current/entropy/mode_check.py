"""Independent one-mode entropy check using the archived two-probe moments.

All entropies are in nats. A thermal shift h changes beta to beta - h.
The modular Hamiltonian always uses the unshifted reference state.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import expm_multiply
from scipy.special import entr


HERE = Path(__file__).resolve().parent
AMPLITUDES = (1., .08, .04, .02, .01, .005)
STEPS = (.01, .001, .0001)


def mode():
    with np.load(HERE.parent / "records.npz") as data:
        i, = np.flatnonzero(data["cuts"] == 1)
        c = data["vacuum"][:2, :2]
        v = (1 + data["noise"]) * c.real
        m = data["means"][:2, i]
    # A phase rotation makes the displacement real and preserves the reference.
    s = abs(c.imag[0, 1]) / np.sqrt(np.linalg.det(v))
    radius = np.sqrt((m @ np.linalg.solve(v, m)) / (4 * s))
    return 2 * np.arctanh(s), radius


def measure(rho, p, state, amplitude=0., shift=0.):
    """Use eigenvalues for S, populations for Delta K and overlaps for D."""
    np.testing.assert_allclose(rho.trace(), 1., rtol=0., atol=2e-14)
    values, u = eigh(rho, driver="ev")
    # Exclude only roundoff at the end of the spectrum. Reject larger defects.
    positive = values > 0
    if -values[~positive].sum() > 1e-14:
        raise ArithmeticError("Density matrix has negative spectral weight")
    x = values[positive]
    entropy, reference = entr(x).sum(), entr(p).sum()
    ds = entropy - reference
    dk = -(rho.diagonal() - p) @ np.log(p)
    joint = abs(u[:, positive])**2 * x
    relative = np.sum(joint * (np.log(x) - np.log(p)[:, None]))
    residual = dk - ds - relative
    np.testing.assert_allclose(residual, 0., atol=1e-13)
    if relative <= 0:
        raise ArithmeticError("Expected a distinct state")
    return dict(levels=len(p), state=state, amplitude=amplitude, thermal_shift=shift,
                S_ref=reference, S=entropy, delta_S=ds, delta_K=dk, D=relative,
                residual=residual)


def check(levels, beta, radius, original):
    n = np.arange(levels)
    p = np.exp(-beta * n)
    p /= p.sum()
    create = np.diag(np.sqrt(n[1:]), -1)
    rows = []
    for a in AMPLITUDES:
        generator = (a * radius) * (create - create.T)
        d = expm_multiply(generator, np.eye(levels))
        plus, minus = (d * p) @ d.T, (d.T * p) @ d
        states = {"plus": plus, "minus": minus, "mix": (plus + minus) / 2}
        old = original[levels, a]
        for name, rho in states.items():
            row = measure(rho, p, name, amplitude=a)
            np.testing.assert_allclose(row["D"], float(old["D_" + name]), rtol=1e-9, atol=1e-14)
            np.testing.assert_allclose(row["delta_K"], beta * (a * radius)**2, rtol=1e-10)
            if name != "mix":
                np.testing.assert_allclose(row["delta_S"], 0., atol=1e-13)
            elif not 0 < row["delta_S"] < np.log(2):
                raise ArithmeticError("Invalid entropy gain for a fair sign")
            rows.append(row)

    variance = (n - p @ n)**2 @ p
    target = beta * variance
    for step in STEPS:
        for h in (-step, step):
            shifted = np.exp(-(beta - h) * n)
            shifted /= shifted.sum()
            rows.append(measure(np.diag(shifted), p, "thermal", shift=h))
        lo, hi = rows[-2:]
        slopes = [(hi[key] - lo[key]) / (2 * step) for key in ("S", "delta_K", "D")]
        curvature = (hi["D"] + lo["D"]) / step**2
        np.testing.assert_allclose(slopes, [target, target, 0.], atol=step**2, rtol=0.)
        np.testing.assert_allclose(curvature, variance, atol=step**2 + 5e-8, rtol=0.)
        print(f"{levels} levels, h = {step:g}, slopes of S, K and D = "
              f"{slopes[0]:.11g}, {slopes[1]:.11g}, {slopes[2]:.5g}. "
              f"First law prediction = {target:.11g}. D curvature = {curvature:.10g}.")
    return rows


def main():
    beta, radius = mode()
    with (HERE.parent / "sign_control.csv").open() as stream:
        original = {(int(r["levels"]), float(r["amplitude"])): r for r in csv.DictReader(stream)}
    low, high = [check(levels, beta, radius, original) for levels in (40, 72)]
    for r, t in zip(low, high):
        for key in ("S", "delta_K", "D"):
            np.testing.assert_allclose(r[key], t[key], atol=1e-13, rtol=0.)
    rows = low + high
    print(f"Maximum |Delta K - Delta S - D| = {max(abs(r['residual']) for r in rows):.4g}")
    with (HERE / "mode.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: f"{value:.15g}" if key != "state" else value
                             for key, value in row.items()})


if __name__ == "__main__":
    main()
