"""Fourier data and analytic density for two Gaussian pulses in log v."""

import numpy as np


# Each row gives the amplitude, center and standard deviation in log v.
_PULSES = ((1.19, -0.213, 1.087), (-0.76, 1.368, 1.271))


def spectrum(k):
    """Return the integral of f(exp(t)) exp(i k t) over all real t."""
    k = np.asarray(k, dtype=np.complex128)
    result = np.zeros_like(k)
    for a, c, s in _PULSES:
        result += a * s * np.sqrt(2 * np.pi) * np.exp(1j * c * k - 0.5 * (s * k) ** 2)
    return result


def density(v):
    """Return pi times the squared derivative of f at positive v."""
    v = np.asarray(v, dtype=float)
    if np.any(~(v > 0)):
        raise ValueError("v must be positive")
    t = np.log(v)
    derivative = np.zeros_like(t)
    for a, c, s in _PULSES:
        z = (t - c) / s
        # Fold the factor 1/v into the exponential for small v.
        derivative -= a * z / s * np.exp(-0.5 * z**2 - t)
    return np.pi * derivative**2


if __name__ == "__main__":
    from scipy.integrate import quad

    def profile(t):
        return sum(a * np.exp(-((t - c) ** 2) / (2 * s**2)) for a, c, s in _PULSES)

    def integrate(k):
        def component(trig):
            value, error = quad(
                lambda t: profile(t) * trig(k * t),
                -np.inf, np.inf, epsabs=2e-13, epsrel=2e-13, limit=300
            )
            assert error < 1e-12
            return value

        return component(np.cos) + 1j * component(np.sin)

    frequencies = np.array([-7.0, -3.2, -1.0, -0.13, 0.0, 0.08, 0.47, 1.4, 2.9, 6.3])
    reference = np.array([integrate(k) for k in frequencies])
    np.testing.assert_allclose(spectrum(frequencies), reference, rtol=1e-12, atol=5e-13)
    np.testing.assert_allclose(spectrum(0.0), integrate(0.0), rtol=1e-12)

    # A small imaginary step checks the derivative in v directly.
    v = np.geomspace(1e-6, 1e6, 251)
    step = 1e-20 * v
    slope = profile(np.log(v + 1j * step)).imag / step
    np.testing.assert_allclose(density(v), np.pi * slope**2, rtol=1e-11, atol=1e-25)
    print("All checks passed.")
