# The arithmetic cost of field attenuation

[Research note 45](atg-amplitude.pdf) · [Offline experiment](amplitude.html) · [Source](atg-amplitude.tex) · [Python calculator](amplitude.py) · [Finite checks](check_amplitude.py)

**Arithmetic comparison allows arbitrarily small positive field amplitudes before rescaling.** In [Note 44](../compatibility/README.md), retaining half the amplitude guarantees compatible preparations for a class of phase averages. Here we test whether ATG requires that much to survive.

## A quarter at one prime

Use the marked pair labels $W_q=w_q\otimes w_{1/q}$ and the calibrated packets of [Note 42](../preparation/README.md). At the prime three give every arm the same random phase with probability $a$, and use independent uniform phases otherwise. At all other primes use the same uniform phase on every arm. The pair operation on these labels is

$$
T_a(W_q)=m_a(q)W_q,\qquad
m_a(q)=
\begin{cases}
1 & v_3(q)=0,\\
a & v_3(q)\ne 0.
\end{cases}
$$

The unit is fixed. The part of a calibrated packet with exponent zero at three tends to zero in norm, so the output approaches $a$ times the original packet. This realization extends to every number of replicas. Two successive uses with $a=1/2$ yield $a=1/4$.

Put $a=2^{-r}$ with $r$ a positive integer. On a word of length $n$ with $s$ nonzero exponents at three, the local linear map multiplies by $2^{-rs}$. The inverse multiplies by $2^{rs}$. Both use one direct copy, have entry height at most $rn$ and need neither approximation error. This meets [Definition 5.1 of Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L925-L1064). The inverse is a tensor restriction. It cannot serve as a unital positive recovery channel.

## What comparison can detect

We charge the action on finite coefficient tables with each prime at a separate tensor site. We keep the same inversion-symmetric relative phase law $\ell$ at every resolution. We do not assume that preparing the input, making the initial stationary measurement or reading out the entire experiment is free.

- **Prime independence** follows if the output of every all-ones product table must be obtainable at zero exponential overhead in direct copies. Every one-site flattening has rank one, so the Fourier coefficients factor. Then the continuous amplitude is $a=\prod_p\ell_p(\{1\})$.
- **Arithmetic height** records a different cost. Retaining the unit label gives a projective operator height of $\log_2 D$ bits, where $D$ is the least common denominator of a finite multiplier table. Theorem 6 gives its asymptotic price even with both ATG errors.
- **A conditional bound** follows if those heights have a uniform supremum $h_*$ and the output approaches $a$ times the packet in norm. For positive response, $a\ge 2^{-h_*}$. A one-bit ceiling would suffice for half transmission. ATG allows arbitrary linear height coefficients.
- **A mean alone can miss the cost.** The integral projection onto multiples of four at three also gives a quarter in the limit. Its squared deviation from the quarter output tends to $3/16$ on unit packets.

## Does equal cost imply equal replica behavior?

Page 16 gives two phase averages at three with field amplitude $1/128$, identical absolute multipliers and exact operator height eight bits. One extends to all replica counts. For the other, a three-arm extension would force the expectation of a square to be $-2271/32768$ on a 16-slot probe. This also shows why comparing only magnitudes can miss incompatibility.

## Reproduce the examples

Open [amplitude.html](amplitude.html) in a browser or use Python 3.10 or later. The calculator and tests use only the standard library. From this directory run

~~~sh
python3 amplitude.py band --L 40
python3 amplitude.py height --r 2 --n 8 --k 12
python3 amplitude.py height --r 2 --n 8 --k 21
python3 amplitude.py remainder --a 1/4 --bits 1
python3 amplitude.py replica --arms 3 --length 16 --sign minus
python3 amplitude.py replica --arms 3 --length 16 --sign plus
python3 amplitude.py replica --arms 10 --length 20 --sign minus
python3 check_amplitude.py
~~~

At 81 labels both finite means are $7/27$. The squared deviations are $1/144$ and $83/432$. For the calibrated column $(1,1)$ sent to $(1,1/4)$ at power eight, changing the tolerance from $2^{-12}$ to $2^{-21}$ increases the minimum total entry height from ten to sixteen bits. This is the exact cost for a specified output in Proposition 10. The calculator also bounds the cost of approximating the specified diagonal matrix.

The checks build rational bands, search dyadic grids, compute finite pointer overlaps and Fourier coefficients, and sum the terms of the replica test. They do not verify the infinite-dimensional arguments. The research note has not been independently peer reviewed.

The vector figure is included. Redrawing it uses ReportLab. To rebuild the paper use pdfLaTeX with Palatino and Helvetica.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-amplitude.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-amplitude.tex
~~~
