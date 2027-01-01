"""Nested arithmetic doubling qubits with the same product reference at both cuts.

Use the full matrix factors AB and B. The later state is the partial trace
over A. Both von Neumann entropy changes are measured from their own reference.
The modular correction is a difference of reference Hamiltonian expectations.
For comparison the normalized trace entropy on a d-level factor is S - log d.
All logarithms are natural. No geometric dynamics or preparation cost is assumed.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.linalg import logm
from scipy.special import entr


TAU = np.diag([2., 1.]) / 3
SIGMA = np.kron(TAU, TAU)
GAP = np.log(2.)
STEPS = (.01, .001, .0001)


def samples():
    yield "reference", 0., SIGMA
    yield "mixed_A", 0., np.kron(np.eye(2) / 2, TAU)
    yield "cold_A", 0., np.kron(np.diag([.9, .1]), TAU)
    yield "B_only", 0., np.kron(TAU, TAU + np.array([[0., .2], [.2, 0.]]))
    # Classical correlations with unchanged marginals.
    yield "classical", 0., .5 * SIGMA + .5 * np.diag([2., 0., 0., 1.]) / 3
    bell = np.array([1., 0., 0., 1.]) / np.sqrt(2)
    yield "bell_mix", 0., .2 * SIGMA + .8 * np.outer(bell, bell)
    for step in STEPS:
        for h in (-step, step):
            yield "shift_A", h, np.kron(TAU + np.diag([-h, h]), TAU)


def entropy(rho):
    eigenvalues = np.linalg.eigvalsh(rho)
    np.testing.assert_allclose(eigenvalues.sum(), 1., rtol=0., atol=1e-14)
    if eigenvalues.min() <= 0:
        raise ValueError("This check uses full rank states")
    return entr(eigenvalues).sum()


def relative(rho, sigma):
    return np.trace(rho @ (logm(rho) - logm(sigma))).real


def delta_k(rho, sigma):
    return -np.trace((rho - sigma) @ logm(sigma)).real


def evaluate(name, h, ab):
    tensor = ab.reshape(2, 2, 2, 2)
    a = tensor.trace(axis1=1, axis2=3)
    b = tensor.trace(axis1=0, axis2=2)
    sab, sa, sb = map(entropy, (ab, a, b))
    ds_ab, ds_b = sab - entropy(SIGMA), sb - entropy(TAU)
    dk_ab, dk_b = delta_k(ab, SIGMA), delta_k(b, TAU)
    dab, da, db = relative(ab, SIGMA), relative(a, TAU), relative(b, TAU)
    mutual = relative(ab, np.kron(a, b))
    change, correction = ds_b - ds_ab, dk_ab - dk_b
    corrected = change + correction
    commutator = np.linalg.norm(ab @ SIGMA - SIGMA @ ab)
    np.testing.assert_allclose(
        [dk_ab - ds_ab, dk_b - ds_b, correction, mutual, corrected, corrected],
        [dab, db, GAP * (a[1, 1] - 1/3), sa + sb - sab, dab - db, da + mutual],
        rtol=0., atol=1e-14)
    if min(da, db, dab, mutual, corrected, sb - sab + GAP) < -1e-14:
        raise ArithmeticError("Unexpected negative information or normalized trace change")
    return dict(state=name, h=h, S_AB=sab, S_B=sb, S_B_minus_S_AB=sb-sab,
                normalized_trace_increment=sb-sab+GAP, delta_S_AB=ds_ab, delta_S_B=ds_b,
                uncorrected=change, delta_K_AB=dk_ab, delta_K_B=dk_b,
                correction=correction, corrected=corrected, D_AB=dab, D_B=db,
                D_drop=dab-db, D_A=da, mutual_information=mutual, split=da+mutual,
                commutator_norm=commutator, scaled_0p9=change+.9*correction,
                scaled_1p1=change+1.1*correction)


def main():
    rows = [evaluate(*sample) for sample in samples()]
    mismatch = max(abs(row["corrected"] - row[key]) for row in rows
                   for key in ("D_drop", "split"))
    print(f"Maximum discrepancy with D_AB - D_B or D_A + I = {mismatch:.4g} nats")
    for row in rows[:6]:
        print(f"{row['state']:10s} uncorrected {row['uncorrected']:+.10g}  "
              f"correction {row['correction']:+.10g}  corrected {row['corrected']:+.10g}")
    assert rows[1]["uncorrected"] < 0 < rows[2]["uncorrected"]
    assert rows[3]["D_B"] > 0 and abs(rows[3]["corrected"]) < 1e-14
    assert rows[5]["commutator_norm"] > 0 and rows[5]["mutual_information"] > 0
    for step, minus, plus in zip(STEPS, rows[6::2], rows[7::2]):
        # A common coefficient multiplying the correction must lie in this interval.
        # Its endpoints approach 1 because the linear term is (coefficient - 1) h log 2.
        lower = -plus["uncorrected"] / plus["correction"]
        upper = -minus["uncorrected"] / minus["correction"]
        assert .9 < lower < 1 < upper < 1.1
        assert plus["scaled_0p9"] < 0 and minus["scaled_1p1"] < 0
        slopes = [(plus[k] - minus[k]) / (2 * step)
                  for k in ("uncorrected", "correction", "corrected")]
        np.testing.assert_allclose(slopes, [-GAP, GAP, 0.], rtol=0., atol=2*step**2)
        # The binary divergence has leading coefficient 1/(2 p (1-p)) at p = 1/3.
        for row in (minus, plus):
            np.testing.assert_allclose(row["corrected"] / step**2, 9/4, rtol=0., atol=2*step)
        print(f"h = +/-{step:g}  slopes {slopes[0]:.10g}, {slopes[1]:.10g}, "
              f"{slopes[2]:.5g}  coefficient range [{lower:.10g}, {upper:.10g}]")
    with Path(__file__).with_name("blocks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{x:.15g}" if k != "state" else x for k, x in row.items()})


if __name__ == "__main__":
    main()
