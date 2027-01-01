"""Exact cardinalities for a reference-weight register on two copies.

All state comparisons use natural logarithms. The cuts are AB and B. The
spectral labels of the two noncommuting modular Hamiltonians are measured
on separate copies. Pointer distributions are constructed before entropies
are computed. No modular energy enters the register entropy calculation.
"""
from itertools import product
from pathlib import Path
import csv

import numpy as np
from scipy.linalg import block_diag, logm
from scipy.special import entr

ROOT = Path(__file__).resolve().parent
Z = np.diag([1., -1.])
X = np.array([[0., 1.], [1., 0.]])
I = np.eye(2)
q = (I + Z/3)/2
rotated = (I + (np.sqrt(15)*X-Z)/12)/2
SIGMA = block_diag(2*q/3, rotated/3)


def marginals(r):
    x = r.reshape(2, 2, 2, 2)
    return x.trace(axis1=1, axis2=3), x.trace(axis1=0, axis2=2)


def pointer(rho, sigma, denominator):
    # Keep eigenvalue labels, with no eigenvector choice inside degeneracies.
    labels = []
    for r, s in ((rho, sigma), (marginals(rho)[1], marginals(sigma)[1])):
        val, u = np.linalg.eigh(s)
        sizes = np.rint(val*denominator).astype(int)
        np.testing.assert_allclose(val, sizes/denominator, atol=1e-14, rtol=0.)
        assert min(sizes) > 0
        labels.append([(k, np.trace(v.T.conj() @ r @ v).real)
                       for k in sorted(set(sizes)) for v in [u[:, sizes == k]]])
    alpha, beta = [], []
    for (m, p), (n, qprob) in product(*labels):
        alpha.append(np.pad(np.full(m, p*qprob/m), (0, denominator-m)))
        beta.append(np.pad(np.full(n, p*qprob/n), (0, denominator-n)))
    alpha, beta = np.array(alpha), np.array(beta)
    np.testing.assert_allclose(alpha.sum(axis=1), beta.sum(axis=1), atol=2e-15)
    np.testing.assert_allclose(alpha.sum(), 1., atol=2e-15)
    # Keeping the flag, erasing it, and reversing which resolution is used.
    sa, sb = entr(alpha).sum(), entr(beta).sum()
    erased = entr(beta.sum(axis=0)).sum()-entr(alpha.sum(axis=0)).sum()
    return np.array([sa, sb, sb-sa, erased, sa-sb])


def run():
    a, b = marginals(SIGMA)
    ka, kb = -logm(SIGMA), -np.kron(I, logm(b))
    comm = np.linalg.norm(ka@kb-kb@ka)
    assert comm > 0.1
    print(f"Modular commutator Frobenius norm {comm:.12g}")
    base = pointer(SIGMA, SIGMA, 18)
    rows = []
    for t in (-.4, -.2, -.05, -.001, 0., .001, .05, .2, .4):
        r = SIGMA + (t/4)*np.kron(Z, Z)
        assert np.linalg.eigvalsh(r).min() > 0
        np.testing.assert_allclose(marginals(r), [a, b], rtol=0., atol=2e-15)
        target = np.trace((r-SIGMA)@(ka-kb)).real
        sa, sb, gain, erased, reverse = pointer(r, SIGMA, 18)-base
        np.testing.assert_allclose([gain, -reverse, -5*t*np.log(2.)/16],
                                   target, atol=3e-15, rtol=0.)
        # Multiplying all cardinalities by 2 changes neither excess entropy.
        twice = pointer(r, SIGMA, 36)-pointer(SIGMA, SIGMA, 36)
        np.testing.assert_allclose(twice[:3], [sa, sb, gain], atol=4e-15, rtol=0.)
        rows.append((t, target, sa, sb, gain, erased, reverse, abs(gain-target)))
    assert abs(rows[-1][1]-rows[-1][5]) > .01
    print(f"Maximum shared register error {max(r[-1] for r in rows):.3g} nats")
    print("t = +0.2   target %.10f   shared %.10f   erased %.10f" %
          (rows[-2][1], rows[-2][4], rows[-2][5]))
    # Additional deterministic noncommuting states with varying marginals.
    rng = np.random.default_rng(815)
    error = 0.
    for _ in range(100):
        g = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        r = g @ g.conj().T
        r /= np.trace(r)
        gain = (pointer(r, SIGMA, 18)-base)[2]
        error = max(error, abs(gain-np.trace((r-SIGMA)@(ka-kb)).real))
    assert error < 4.e-15
    print(f"100 complex states, maximum error {error:.3g} nats")
    with (ROOT/"register.csv").open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow("t L delta_S_a delta_S_b difference erased reversed error".split())
        out.writerows([f"{v:.13g}" for v in row] for row in rows)


if __name__ == "__main__":
    run()
