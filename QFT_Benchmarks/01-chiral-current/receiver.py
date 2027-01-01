"""A fixed current source, translated log-coordinate probes, and a covariance-only reader.

The arithmetic inputs are exact two-point coefficients in the replicated
Gaussian limit. No spatial stress profile enters this module.
"""
from dataclasses import dataclass
from math import log, pi
import numpy as np
from scipy.linalg import cholesky, solve_triangular


@dataclass(frozen=True)
class Settings:
    shells: int = 2048
    bins: int = 8
    probes: int = 64
    decay: float = 2.
    noise: float = 1.e-9
    step: float = .025

    def cuts(self):
        n = round(5 / self.step)
        return np.exp(np.arange(-n, n+1) * self.step)


def labels(shells, bins):
    """Positive rational midpoints in each octave, with exact log-cell widths.

    Keep logs. The last ratios need not be representable as floating-point numbers.
    """
    r = np.arange(bins)
    k = (np.arange(shells)[:, None]*log(2) + np.log1p((r+.5)/bins))/(2*pi)
    w = np.log1p(1./(bins+r))/(2*pi)
    return k.ravel(), np.tile(w, shells)


def correlations(k, w, spectrum, cuts, probes, decay):
    """Return vacuum C and coherent first moments in a translated family.

    Probe j has log-coordinate envelope zero for y <= 0, otherwise
    y exp(-decay*y) L_j^(1)(2 decay y)/(j+1). Its Fourier transform
    uses the positive exponential convention. Translation gives the phase below.
    """
    ratio = (-decay-1j*k)/(decay-1j*k)
    g = np.empty((len(k), probes), complex)
    g[:, 0] = 1/(decay-1j*k)**2
    for j in range(1, probes):
        g[:, j] = g[:, j-1]*ratio
    # The common Mellin phase cancels. Form the two orders separately.
    forward = w*k/(-np.expm1(-2*pi*k))
    backward = forward*np.exp(-2*pi*k)
    c = ((g.conj().T*forward)@g + (g.T*backward)@g.conj())
    signal = (forward-backward)*np.conj(spectrum(k))
    m = np.empty((probes, len(cuts)))
    for i in range(0, len(cuts), 32):
        phase = np.exp(1j*np.outer(k, np.log(cuts[i:i+32])))
        m[:, i:i+32] = 2*(g.T@(signal[:, None]*phase)).imag
    return (c+c.T.conj())/2, m


def relative_entropy(c, means, noise):
    """Equal-covariance displaced Gaussian relative entropies in nats.

    Whiten the symmetric form with a calibrated additive noise noise*Re(C).
    In each skew pair the thermal log-ratio is 2 atanh(s). The continuous
    extension at s=0 is the commuting Gaussian answer.
    """
    v = (1+noise)*c.real
    r = solve_triangular(cholesky(v, lower=True), np.eye(len(v)), lower=True)
    h = 1j*r@c.imag@r.T
    s, u = np.linalg.eigh((h+h.T.conj())/2)
    s = np.abs(s)
    if np.max(s) >= 1:
        raise ArithmeticError("Unresolved pure symplectic mode")
    weights = np.divide(np.arctanh(s), s, out=np.ones_like(s), where=s>0)
    z = u.conj().T@(r@means)
    return .5*weights@(np.abs(z)**2)


def curvature(cuts, entropy):
    """Three-point divided difference in physical cut coordinate, divided by 2 pi."""
    return np.diff(np.diff(entropy)/np.diff(cuts))/(pi*(cuts[2:]-cuts[:-2]))


def predict(spectrum, settings=Settings()):
    k, w = labels(settings.shells, settings.bins)
    a = settings.cuts()
    c, m = correlations(k, w, spectrum, a, settings.probes, settings.decay)
    d = relative_entropy(c, m, settings.noise)
    return a, d, curvature(a, d)


def score(a, prediction, density):
    """Relative L1 error, including any negative reconstructed density."""
    x = a[1:-1]
    dx = .5*(a[2:]-a[:-2])
    truth = density(x)
    return np.dot(dx, np.abs(prediction-truth))/np.dot(dx, truth)
