"""Keep the first two probes at a = 1 and forget a fair pulse sign."""

import csv
from pathlib import Path

import numpy as np
from scipy.linalg import expm, svd
from scipy.special import kl_div

from pulses import spectrum
from receiver import Settings, correlations, labels, relative_entropy


HERE = Path(__file__).resolve().parent
LEVELS = (40, 72)
AMPLITUDES = (1., .08, .04, .02, .01, .005)


def oscillator():
    settings = Settings()
    k, w = labels(settings.shells, settings.bins)
    c, m = correlations(k, w, spectrum, np.array([1.]), 2, settings.decay)
    whitening = np.linalg.inv(np.linalg.cholesky((1 + settings.noise) * c.real))
    s12 = (whitening @ c.imag @ whitening.T)[0, 1]
    s = abs(s12)
    if not 0 < s < 1:
        raise ArithmeticError("Expected a mixed oscillator")
    m1, m2 = whitening @ m[:, 0]
    z = (m1 + 1j * np.sign(s12) * m2) / (2 * np.sqrt(s))
    q = (1 - s) / (1 + s)
    branch = relative_entropy(c, m, settings.noise)[0]
    np.testing.assert_allclose(-np.log(q) * abs(z)**2, branch, rtol=1e-12)
    return s, q, z, branch


def measure(factor, thermal):
    """Measure excess number and relative entropy of rho = factor factor*."""
    populations = np.sum(abs(factor)**2, axis=1)
    np.testing.assert_allclose(populations.sum(), 1., atol=2e-14, rtol=0.)
    excess = np.arange(len(thermal)) @ (populations - thermal)

    # Singular values avoid negative eigenvalues in the small thermal tail.
    u, singular, _ = svd(factor, full_matrices=False, lapack_driver="gesvd")
    # The linear terms in scalar KL cancel between two unit traces.
    # Each summand is nonnegative, even when the mixed entropy is tiny.
    x, p = np.broadcast_arrays(singular[None, :]**2, thermal[:, None])
    terms = kl_div(x, p)
    # Near equality use log1p and subtract the small difference directly.
    close = abs(x - p) < 0.1 * p
    delta = x[close] - p[close]
    terms[close] = x[close] * np.log1p(delta / p[close]) - delta
    entropy = np.sum(abs(u)**2 * terms)
    return excess, entropy


def evaluate(levels, amplitude, q, z, branch):
    thermal = q**np.arange(levels)
    thermal /= thermal.sum()
    create = np.diag(np.sqrt(np.arange(1, levels)), -1)
    alpha = amplitude * z
    d = expm(alpha * create - alpha.conjugate() * create.T)
    plus = d * np.sqrt(thermal)
    minus = d.conj().T * np.sqrt(thermal)
    # Concatenate the factors so the density matrices add incoherently.
    mixture = np.hstack((plus, minus)) / np.sqrt(2)
    e_plus, d_plus = measure(plus, thermal)
    e_minus, d_minus = measure(minus, thermal)
    e_mix, d_mix = measure(mixture, thermal)

    target = amplitude**2 * branch
    np.testing.assert_allclose([e_plus, e_minus, e_mix], abs(alpha)**2, rtol=1e-10)
    np.testing.assert_allclose([d_plus, d_minus], target, rtol=1e-10)
    if not 0 < d_mix < target:
        raise ArithmeticError("Expected strictly less distinguishability after mixing")
    return dict(levels=levels, amplitude=amplitude, excess_plus=e_plus,
                excess_minus=e_minus, excess_mix=e_mix, D_receiver=target,
                D_plus=d_plus, D_minus=d_minus, D_mix=d_mix,
                D_mix_over_amp2=d_mix / amplitude**2, D_mix_over_amp4=d_mix / amplitude**4)


def main():
    s, q, z, branch = oscillator()
    rows = [evaluate(n, a, q, z, branch) for n in LEVELS for a in AMPLITUDES]
    low, high = rows[:len(AMPLITUDES)], rows[len(AMPLITUDES):]
    for r, t in zip(low, high):
        np.testing.assert_allclose(t["D_mix"], r["D_mix"], rtol=1e-9)
    x, y = high[-2:]
    ratios = [x[key] / y[key] for key in ("excess_mix", "D_plus", "D_mix")]
    np.testing.assert_allclose(ratios, [4., 4., 16.], rtol=.005)
    with (HERE / "sign_control.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.10g}" for k, v in row.items()})

    lines = [
        "Fair sign control at cut a = 1 using probes 0 and 1",
        f"Added covariance = {Settings().noise:g} times the real vacuum covariance",
        f"s = {s:.12g}   thermal ratio = {q:.12g}   z = {z:.12g}",
        f"Fock levels = {LEVELS[0]} and {LEVELS[1]}",
        "Relative entropies are in nats. Excess number is the oscillator energy in level spacings.",
        "The field energy density is also unchanged since the squared derivative is even in the pulse sign.",
        "",
        "Levels  Amplitude   Excess (+)   Excess (mix)   D receiver    D (+)         D (mix)       D (mix) / amplitude^4",
    ]
    for r in rows:
        lines.append(f"{r['levels']:>6}  {r['amplitude']:>9g}   {r['excess_plus']:.6e}  "
                     f"{r['excess_mix']:.6e}   {r['D_receiver']:.6e}  {r['D_plus']:.6e}  "
                     f"{r['D_mix']:.6e}  {r['D_mix_over_amp4']:.6e}")
    lines.extend([
        "",
        f"Ratios at amplitudes {x['amplitude']:g} and {y['amplitude']:g} with {LEVELS[1]} levels",
        f"Excess number = {ratios[0]:.8g}   D (+) = {ratios[1]:.8g}   D (mix) = {ratios[2]:.8g}",
        "This tests the weak pulse limit for one mode only.",
    ])
    report = "\n".join(lines) + "\n"
    (HERE / "sign_control.txt").write_text(report)
    print(report, end="")


if __name__ == "__main__":
    main()
