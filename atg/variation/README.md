# Dirac energy and variation under prime shifts

[Research note 41](atg-variation.pdf) · [LaTeX source](atg-variation.tex) · [Offline experiment](variation.html) · [Calculator](variation.py) · [Finite checks](check_variation.py)

Can the [calibrated self-dual operator](../diagonal/README.md) compel the variation of [Note 40](../marking/README.md) to vanish while retaining a nonzero continuous sector? **Its spectral law and commutator bounds leave a phase choice.** A mixed measurement with the marked prime detects the choice. The requirement to maximize the real overlap would add the missing selection principle.

## What happens to the phase?

The Dirac operator preserves the rational label in both summands. Thus the vector spectral distribution of an arithmetic packet depends only on the squared magnitudes of its coefficients. The sign $(-1)^{v_3(q)}$ commutes with the signed Dirac operator, the stabilized additive Fourier transform and real reflection. It gives a second preparation with the same commutator cost. We keep all marked operators fixed when testing these preparations.

Let $\alpha_p=\psi(w_p^*w_p)$, let $s$ be the averaging scale, and fix the log band $|\log q|\le K$. The following fractions refer to squared norm in the limit of the generated shift representation.

| Preparation with the heat magnitudes of Note 40 | Continuous fraction | Limiting normalized variation |
| --- | --- | --- |
| Nonnegative amplitudes | 1 | 0 |
| Parity sign at three | 0 | $8K\alpha_3$ |
| Apply the parity sign only when $\lvert v_3(q)\rvert>a\sqrt{s}$ | $\rho_a$ | $8K\alpha_3(1-\rho_a)$ |

Here $\rho_a$ is the probability that the absolute value of the conditional Gaussian exponent at three is at most $a$. With all primes active, $a=0.2$ and $K=1$, this gives about **48.40% continuous mass** and **0.30980 variation**. The threshold sign is a local change of packet coefficients at three and eventually fixes every individual label. We claim equality of the full vector spectral laws for all three preparations. The exact equality of finite commutator norms uses the character in the second row.

## What happens to cost?

- Pages 5–8 prove a height estimate in a geometric spin slot. A uniform Dirac energy bound or a uniform commutator bound for bounded normalized outputs leaves no nonzero continuous limit on the arrow span.
- Pages 9–13 compute the joint limit of real log frequency and scaled rational height. A fixed positive Dirac heat time removes the escaping vectors. Time $\tau/s$ retains a nonzero response in the specified geometric copy. Tomita–Takesaki time stays unchanged.
- Pages 17–20 compute the optimal squared state error for approximating the specified heat packets. At commutator budget $\exp(b\sqrt{s})$ the relative squared error tends to $1-F_*(2b)$, where $F_*$ is the limiting distribution function of log height divided by $\sqrt s$. Every $b>0$ retains a nonzero fraction. Separate prime windows also retain positive mass.
- Pages 21–22 recover the fluctuation covariance of [Note 38](../emergence/README.md) and give a necessary and sufficient interference test for vanishing variation. Charging the observable before the sharp corner cut does not imply a free implementation of the common log measurement at separated ATG sites.

## Reproduce

Use Python 3.10 or later. The calculator and tests need only the standard library.

```sh
python3 variation.py limits
python3 variation.py phase --a 0.2
python3 variation.py table --b 0.15 --tau 1
python3 variation.py phase --s 1024 --a 0.4
python3 check_variation.py
```

The browser and finite tables activate two and three with rates from the full arithmetic state. The phase tab directly sums the variation for $K=1$. The other tabs use $1\le q<2$. They show finite height statistics and the limiting cost and heat formulas. The finite height cutoff is a diagnostic for the asymptotic budget law. The finite heat statistic omits the Dirac offset, ceiling and physical resolution whose contributions vanish in Theorem 7. The limits command also evaluates the uncut phase formula with all primes.

The normalizing series and source rates use the first 127 real sections of [Note 19](../modular/README.md). The omitted unnormalized mass is bounded by $(1+1/128)2^{-127}$. The full-law variance calculation also truncates the prime sum below 128. Poisson probabilities of mean $\lambda$ are computed by recurrence from the mode, retaining nonnegative indices out to $13\sqrt{\lambda+1}+30$ on either side of the mean, rounded outward and renormalized. The scale is restricted to integers from 1 through 16,384. Values include floating-point error.

Checks include separate factorial sums and exact rational band membership at small scales, characteristic functions and second moments at larger scales, Gaussian quadrature, and finite label and phase identities. The analytic results have not been independently peer reviewed.

## Build

The vector plot is included. The first command optionally regenerates it using ReportLab.

```sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-variation.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-variation.tex
```
