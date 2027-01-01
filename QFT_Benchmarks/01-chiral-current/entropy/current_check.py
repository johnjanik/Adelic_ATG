"""Entropy of a centered Gaussian random displacement of the archived pulse.

The amplitude is a single N(0,t) random variable per field realization.
Only its covariance enters the zero-mean Gaussian calculation. No sampled
finite-count claim is made. Grading by the spatial derivative comes last.
"""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import cholesky, solve_triangular
from scipy.special import entr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from receiver import curvature, relative_entropy, score


def whiten(v, omega):
    r = solve_triangular(cholesky(v, lower=True), np.eye(len(v)), lower=True)
    h = 1j*r@omega@r.T
    return r, (h+h.conj().T)/2


def entropy(h):
    s = np.linalg.eigvalsh(h)[len(h)//2:]
    if not (0 < s.min() and s.max() < 1):
        raise ArithmeticError("Not a faithful finite-mode Gaussian")
    n = (1-s)/(2*s)
    return (entr(n) - entr(n+1)).sum()


def relative_integrand(x):
    # x-log(1+x) without loss of accuracy for weak pulses.
    poly = x*x*(.5+x*(-1/3+x*(.25+x*(-.2+x/6))))
    return np.where(x < 1.e-3, poly, x-np.log1p(x))


def analyze(c, noise, extra, variances):
    """extra[i] is the rank-one second moment increment at unit variance."""
    v = (1+noise)*c.real
    r, h = whiten(v, c.imag)
    ref = entropy(h)
    s,u = np.linalg.eigh(h)
    # Contract a real covariance with the spectral projectors of the vacuum.
    # No choice of a pulse vector or phase is required by this calculation.
    g = u.conj().T@r
    weights = np.einsum('ki,aij,kj->ka',g,extra,g.conj(),optimize=True).real
    assert weights.min() > -1.e-12
    weights = np.maximum(0,weights)
    # Substitution u=1-exp(-w) resolves the almost pure modes.
    def integrand(w):
        j = np.exp(-w)
        f = (1/(1-s*s + s*s*j*(2-j)))@weights
        z = variances[:,None]*f
        return j/2*np.stack([z,np.log1p(z),relative_integrand(z)])
    (k,ds,d),err = quad_vec(integrand,0.,np.inf,epsabs=1.e-12,epsrel=2.e-13,
                            norm='max')
    # Independent entropy difference from the symplectic eigenvalues of both states.
    symp = np.array([[entropy(whiten(v+t*m,c.imag)[1])-ref for m in extra]
                     for t in variances])
    np.testing.assert_allclose(symp,ds,atol=5.e-11,rtol=1.e-11)
    np.testing.assert_allclose(k,ds+d,atol=2.e-12,rtol=2.e-13)
    print(f"Reference entropy {ref:.10g} nats. Integral error estimate {err:.3g}")
    print(f"Maximum |Delta S - symplectic estimate| {np.max(abs(ds-symp)):.4g}")
    print(f"Maximum |Delta K - D - Delta S| {np.max(abs(k-d-ds)):.4g}")
    return k,ds,d,symp


def main():
    with np.load(HERE.parent/'records.npz') as z:
        a,c,m,noise = (z[key] for key in ('cuts','vacuum','means','noise'))
    t = np.array([1.,.1,.01,.001,.0001])
    # Prepare one synthetic *covariance* per cut, not the field energy.
    extra = np.einsum('ia,ja->aij',m,m)
    k,ds,d,direct = analyze(c,noise,extra,t)
    # Verify normalization separately by the archived coherent-state routine.
    branch = relative_entropy(c,m,noise)
    np.testing.assert_allclose(k,t[:,None]*branch,atol=3.e-11,rtol=3.e-11)
    from pulses import density  # Only the scoring calculation reads the spatial truth.
    i, = np.flatnonzero(a==1)
    rows = []
    with (HERE/'cuts.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['variance','cut','delta_K','delta_S','D','delta_S_symplectic'])
        for j,v in enumerate(t):
            for col in zip(a,k[j],ds[j],d[j],direct[j]):
                w.writerow([v]+[f'{q:.14g}' for q in col])
            errors = [100*score(a,curvature(a,y)/v,density)
                      for y in [d[j],ds[j],d[j]+direct[j],k[j]]]
            assert errors[-1] < .39 and errors[-2] < .39
            rows.append([v,k[j,i],ds[j,i],d[j,i],ds[j,i]/k[j,i],*errors])
    with (HERE/'profiles.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['variance','K_at_1','S_change_at_1','D_at_1','S_fraction_at_1',
                    'D_error_pct','S_error_pct','D_plus_S_error_pct','K_error_pct'])
        for row in rows:
            w.writerow([f'{v:.11g}' for v in row])
    print((HERE/'profiles.csv').read_text(),end='')


if __name__ == '__main__':
    main()
