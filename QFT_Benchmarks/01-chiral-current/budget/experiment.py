"""Budgeted chiral experiment. This module knows no holdout parameters."""
from pathlib import Path
from math import comb, log, pi
import sys

import numpy as np

SOURCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE))
from receiver import Settings, labels, relative_entropy, curvature

J, B = 36, 8
SHOTS, BITS = 2**18, 18
SEED, REPEATS = 731042, 16
P = Settings()
CUTS = P.cuts()
K, WEIGHT = labels(J, B)
POL = np.tanh(pi*K)
GAIN = np.sqrt(WEIGHT*K)
OCTAVE = np.repeat(np.arange(J), B)
LOW = (17+2*np.arange(B))/16
LOW_GRID = np.tile(LOW, J)


def rounded(x, bits):
    y = np.asarray(x)
    if np.iscomplexobj(y):
        return rounded(y.real, bits)+1j*rounded(y.imag, bits)
    return np.ldexp(np.rint(np.ldexp(y, bits)), -bits)


def match_mass(j):
    """Probability of the source band in 6j conditioned doubling records."""
    if j == 0:
        return 1.
    return sum(comb(6*j, k)*2**(6*j-k) for k in range(6*j+1)
               if 3*j <= 2*k < 5*j)/3**(6*j)


def supply():
    # Independent raw positions. Z is the normalization of the arithmetic state.
    from math import lcm
    l, z = 1, 0.
    for m in range(1, 65):
        l = lcm(l,m)
        z += np.log1p(1./m)/l
    # The shell tail is < 2**-62. Only the simulation uses rounded rates.
    low = log(33/32)/(16*z)*(1+1/LOW_GRID)
    double = 1.5*log(4/3)/(2*z)
    match = (LOW_GRID/(1+LOW_GRID) * np.repeat([match_mass(j) for j in range(J)],B)
             * (1+np.exp(-2*pi*K)))
    match[OCTAVE == 0] = 1.
    return low, double, match


def program(spectra, bits=BITS):
    """Compile the specified displacement into a dyadic success Kraus block."""
    b = GAIN*spectra/np.sqrt(POL)
    theta = np.abs(b)
    if np.any(theta > .68):
        raise ValueError("Outside the declared rotation range")
    ratio = np.divide(np.tan(theta), theta, out=np.ones_like(theta), where=theta>0)
    v = rounded(.75*ratio*b, bits)
    p = .75**2 + abs(v)**2
    if np.any(p > 1):
        raise ValueError("Invalid contraction")
    # Signed contrasts of the Y and -X projective readouts conditional on success.
    means = 1.5*POL*v/p
    return p, np.stack([means.real,means.imag], axis=-1)


def run(spectra, shots=SHOTS, bits=BITS, repeats=REPEATS, seed=SEED):
    """Simulate the capped experiment via sufficient binomial counts, no retries."""
    rng = np.random.default_rng(seed)
    low, double, match = supply()
    p, means = program(spectra, bits)
    shape = (repeats,)+means.shape
    # One independent pool per pulse, repetition, label and quadrature.
    successes = [
        rng.binomial(6400*shots,low[:,None],size=shape) - 16*shots,
        rng.binomial((80*6*OCTAVE*shots)[:,None],double,size=shape)
        - (16*6*OCTAVE*shots)[:,None],
        rng.binomial(16*shots,match[:,None],size=shape) - 2*shots,
        rng.binomial(2*shots,p[...,None],size=shape) - shots,
    ]
    successes[1][..., OCTAVE == 0, :] = np.iinfo(np.int64).max  # no doublers there
    margins = np.stack([s.min(axis=(-2,-1)) for s in successes],axis=-1)
    counts = rng.binomial(shots,(1+means)/2,size=shape)
    counts[(margins<0).any(axis=-1)] = -1
    return counts,margins


def invert(contrasts):
    """Recover field amplitudes on the calibrated small-angle branch."""
    y = contrasts[...,0]+1j*contrasts[...,1]
    radius = np.minimum(abs(y)/POL,.99)
    unit = np.divide(y,abs(y),out=np.zeros_like(y),where=abs(y)>0)
    return .5*np.sqrt(POL)*np.arcsin(radius)*unit


def calibration():
    """Fixed known vacuum and translation table. No source or fitted means."""
    k,w = labels(P.shells, P.bins)
    g = np.array([1/(P.decay-1j*k)**2*((-P.decay-1j*k)/(P.decay-1j*k))**i
                  for i in range(P.probes)]).T
    f = w*k/(-np.expm1(-2*pi*k))
    c = (g.conj().T*f)@g+(g.T*(f*np.exp(-2*pi*k)))@g.conj()
    c = rounded((c+c.T.conj())*.5,44)
    trans = rounded(np.exp(1j*np.outer(K,np.log(CUTS))),44)
    analysis = rounded(2*g[:len(K)].T*GAIN,44)
    return c,analysis,trans


def decode(contrasts, cal, mean_bits=30):
    """Common-readout prediction. No spatial truth enters this stage."""
    c, analysis, trans = cal
    alpha = invert(contrasts)
    means = (analysis@(alpha.conj()[:,None]*trans)).imag
    if mean_bits is not None:
        means = rounded(means,mean_bits)
    d = relative_entropy(c,means,P.noise)
    return curvature(CUTS,d)
