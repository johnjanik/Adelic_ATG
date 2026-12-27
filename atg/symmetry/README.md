# Symmetries of the calibrated Dirac geometry

Adelic ATG · Research note 37

[Read the note](atg-symmetry.pdf) · [Open the experiments locally](symmetry.html) · [LaTeX source](atg-symmetry.tex) · [Calculator](symmetry.py) · [Finite checks](check_symmetry.py) · [Series](../README.md)

**Yes, up to a fixed relabelling of the clocks**, if one reversible action on the ambient records preserves the original shell and the replicated squared energy. A symmetry acting only on the enlarged Hilbert space can change both tests.

## Which symmetry?

On $s$ independent copies use the explicit calibrated operator of [Note 6](../diagonal/atg-diagonal.pdf) and the joint spectral sum

$$
\mathcal E_s=\sum_{j=1}^s D_{\Delta,j}^2 .
$$

This is the square of a Clifford sum. The choice places the energy on the very records of [Note 36](../conditioning/atg-conditioning.pdf). It is additional to the separate coefficient construction of [Note 20](../measured/atg-measured.pdf).

One common reversible record action means that the unitary normalizes the factor of all bounded record operators acting by identity on the auxiliary labels. Equivalently it is $U\otimes V$. The record unitary $U$ can initially mix all fields. The label unitary $V$ can mix all auxiliary and spin indices. No individual translation block is marked.

Up to scalar phase, all possible record actions for this energy are

$$
U=\Pi_\pi\bigotimes_{j=1}^s\mathcal F^{a_j} R^{b_j},
\qquad a_j\in\mathbb Z/4,\quad b_j\in\mathbb Z/2,
$$

where $\mathcal F$ is additive Fourier transformation on a complete field and $R$ is real reflection. The positive shell $(1/2,1)^s\times\widehat{\mathbb Z}^s$ leaves a permutation of complete fields and a finite sign per field, common across its primes.

| Record actions modulo phase | General count | Two fields |
| --- | --- | --- |
| Preserve the squared energy | $8^s s!$ | 128 |
| Also preserve the original shell | $2^s s!$ | 8 |
| Also keep each clock label fixed | $2^s$ | 4 |

These are counts for the square. The single-field signed operator on its original space excludes the finite reversal through the opposite winding indices at $1,-1$ modulo three. With an exterior algebra as the extra Clifford factor, all actions above lift to the signed Clifford sum by simultaneously permuting and changing signs of the Clifford generators (page 16).

## What does the energy detect?

1. At geometric scale three an eigenvalue of the sum of squares has reduced denominator nine after multiplication by $2^{40}$. Without a coupled metric pair this scaled value would be an algebraic integer.
2. Physical matrix elements of the heat recover both spin matrix units. Their short-time behavior identifies the diagonal spin direction. The polar unitary of a remaining entry is a translation.
3. Combining translations with their Fourier partners identifies each field. The first resolution fixes the scales. A limit of shrinking finite windows on the ground projection fixes the remaining origin.

The classification preserves the positive chamber, relabels $|r_j|<2^k$ without changing $k$, and preserves the full height $\log(\|r\|_2/c(x))$ for $s\ge2$. Hence [conditional modular stability](../conditioning/atg-conditioning.pdf) follows. The simultaneous dilation arrows on the records survive too, without imposing them as a premise.

## A second route and a counterexample

Pages 17–20 start with normalization of the represented regular crossed product and the shell and Fourier hypotheses of Note 36. The identity graph coefficient and a moment argument recover the full position algebra. Even before using the energy, the real action is a permutation and the finite action is orthogonal over the profinite integers. Energy forces the fields to move together.

Page 21 drops the common action on records. A conditional exchange in an uncoupled spin slot preserves each signed Dirac operator, stabilized Fourier transformation and the entire integral strip. On a specific wave it takes both the first clock and the height band from probability one to zero. This is why Hilbert-space commutation alone is insufficient.

## Reproduce the examples

Open `symmetry.html` locally. The experiments run offline. In this directory use Python 3.10 or later. The calculator uses the standard library. The checks also use NumPy.

```sh
python3 symmetry.py group 2
python3 symmetry.py level 3 5 2
python3 symmetry.py centers 12
python3 symmetry.py packet
python3 check_symmetry.py
```

The energy example uses scale 3, offset $N=5$ and two fields. The centers calculation lists seed labels before global signs and symmetry copies. Several labels can give the same point. The finite checks include the heat matrix, polar decomposition, a local Fourier projection and the conditional exchange. They cannot establish the infinite-dimensional proof, which has not been independently peer reviewed.

## Build the note

The vector figure is included. To redraw it, run `python3 heat.py` with ReportLab installed.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-symmetry.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-symmetry.tex
```
