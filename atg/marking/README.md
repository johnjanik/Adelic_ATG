# Marked multiplication and the continuous sector

[Research note 40](atg-marking.pdf) · [LaTeX source](atg-marking.tex) · [Offline experiment](marking.html) · [Calculator](marking.py) · [Finite checks](check_marking.py)

Does keeping the actual rational arrows select a nonzero continuous sector? **The arrows give a canonical construction. Its occurrence in a given experiment is a separate condition.** The distinction matters for the local net of [Note 38](../emergence/README.md) and the continuity test of [Note 39](../transport/README.md).

## What the marks determine

Keep each element $w_q=eU_qe$ of the [arithmetic corner](../modular/README.md). Write $P_q=w_q^*w_q$, $\mu_q=\psi(P_q)$ and $e_q=w_q\Omega_\psi/\sqrt{\mu_q}$. Left multiplication by $w_r$ compressed to the closed span of these vectors has the form

$$
 B_r e_q=\frac{\psi(P_qP_{rq})}{\sqrt{\mu_q\mu_{rq}}}\,e_{rq}.
$$

The common source has positive measure for every pair. This fixes the polar unitary $S_r e_q=e_{rq}$, including its phase. For example, taking $q=3/2$ and $r=8/9$ gives a compressed coefficient of about $0.461277$ and a polar coefficient of $+1$. Retaining only the multiplication rules allows a separate character to rephase the arrows.

The identity character on the algebra of polar shifts takes value one on every $S_r$. Along its modular orbit the value becomes $r^{iu}$. With Lebesgue measure in $u$ this gives a continuous representation. The positive generator $P=e^{2\pi u}$ has the required imaginary powers. The orbit is dense in the dual group but has Haar measure zero. The original normalized arrow span therefore has zero continuous part. The same obstruction survives in the height experiment even after allowing compressions of every fixed marked word.

## Compare two preparations

Use the measured prime weights $\mu_p$ as symmetric jump rates on prime exponents. The positive square roots of the resulting probabilities give amplitudes. After normalization on compact log intervals the exact shifts converge to translations. The fluctuations recover the modular graph of Note 38 with the original state time. This choice of averaging is explicit and the limiting representation is independent of the rates under the hypotheses on page 16.

Keep the arrows fixed and change the amplitudes by the sign $(-1)^{v_3(q)}$. In the packet limit the shifts now approach $-I$ along $(9j+3)/(9j+2)\to1$. Even a sign that eventually fixes each individual label can have this effect. The sign acts reversibly at a single coefficient site at zero ATG height. Preparing or reading a common log band across several sites can still cost copies.

Equation (14) on page 19 gives a necessary and sufficient test for the untwisted limit of these packets. The normalized mean squared change of amplitudes along the marked prime shifts must vanish on every compact log band. ATG comparison allows signs that violate this test. Whether calibrated spectral geometry supplies it remains open.

## Reproduce

Run these commands here with Python 3.10 or later. The calculator and checks use only the standard library.

```sh
python3 marking.py product 8/9 3/2
python3 marking.py table
python3 marking.py table --u -8 --v 5
python3 marking.py band 64 --u -1 --v 1
python3 check_marking.py
```

The product command takes $r$ followed by $q$. Both $q$ and $rq$ must lie in $[1/32,32]$ with denominators at most 10,000. The source integral and its normalizer stop at inverse real coordinate 128. Each omitted unnormalized tail is at most $(1+1/128)2^{-127}$ by Note 19. The numerical outputs also incur floating-point error.

The band and table commands use active primes two and three, shift $2^u3^v$ and band $1\le q<2$. The band command accepts integer scales from 1 through 1024. Each Poisson sum of mean $\lambda$ stops at $\lceil\lambda+13\sqrt{\lambda+1}+30\rceil$. The phase tab of the offline experiment uses the limiting formula for the full rational group.

The checks cover source integrals, polar coefficients, prime exponent laws, signed overlaps and modular covariance. They do not establish the limit theorems. The note has not been independently peer reviewed.

## Build

The vector figure is included. The optional first command redraws it with ReportLab.

```sh
python3 heat.py
pdflatex -interaction=nonstopmode -halt-on-error atg-marking.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-marking.tex
```
