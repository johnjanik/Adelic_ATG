"""Twenty independent draws of asymmetric pulses in the log coordinate."""

import numpy as np


_SEED = 14099957261970923313554111480808913863
# Columns are A, B, c, d, s, r.
_LO = np.array([0.85, -0.90, -0.35, 1.15, 1.04, 1.19])
_HI = np.array([1.25, -0.55, 0.05, 1.60, 1.18, 1.35])
PARAMS = np.random.Generator(np.random.PCG64(_SEED)).uniform(_LO, _HI, (20, 6))


def spectrum(k):
    """Return one row per pulse using the positive Fourier phase exp(i k t)."""
    k = np.atleast_1d(np.asarray(k, dtype=np.complex128))
    a, b, c, d, s, r = PARAMS.T[:, :, None]
    first = a * s * np.exp(1j * k * c - 0.5 * (s * k)**2)
    second = b * r * np.exp(1j * k * d - 0.5 * (r * k)**2)
    return np.sqrt(2 * np.pi) * (first + second)


def density(v):
    """Return pi times the squared derivative in v for each pulse."""
    v = np.atleast_1d(np.asarray(v, dtype=float))
    if not np.all(v > 0):
        raise ValueError("v must be positive")
    t = np.log(v)
    a, b, c, d, s, r = PARAMS.T[:, :, None]
    u, w = (t - c) / s, (t - d) / r
    first = -a * u / s * np.exp(-0.5 * u**2 - t)
    second = -b * w / r * np.exp(-0.5 * w**2 - t)
    return np.pi * (first + second)**2


if __name__ == "__main__":
    from scipy.integrate import quad_vec

    assert PARAMS.shape == (20, 6)
    assert np.all((PARAMS >= _LO) & (PARAMS <= _HI))
    assert np.unique(PARAMS, axis=0).shape == (20, 6)
    k = np.array([-6.5, -3.1, -1.68, -0.25, 0., 0.073, 0.63, 1.2, 2.9, 4.75, 7.])
    v = np.geomspace(1e-6, 1e6, 257)
    h = 1e-20 * v
    transforms, energies = spectrum(k), density(v)
    assert transforms.shape == (20, len(k))
    assert energies.shape == (20, len(v))
    for index, (a, b, c, d, s, r) in enumerate(PARAMS):
        def pulse(t):
            return (a * np.exp(-(t-c)**2 / (2*s*s))
                    + b * np.exp(-(t-d)**2 / (2*r*r)))

        integral, error = quad_vec(
            lambda t: pulse(t) * np.exp(1j * k * t),
            -np.inf, np.inf, epsabs=2e-13, epsrel=2e-13, norm="max"
        )
        assert error < 2e-12
        np.testing.assert_allclose(transforms[index], integral, rtol=2e-12, atol=5e-13)
        derivative = pulse(np.log(v + 1j * h)).imag / h
        np.testing.assert_allclose(energies[index], np.pi * derivative**2,
                                   rtol=5e-11, atol=1e-25)
    print("All checks passed.")
