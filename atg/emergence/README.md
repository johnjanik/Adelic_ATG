# From arithmetic modular time to a local net

[Research note 38](atg-emergence.pdf) · [LaTeX source](atg-emergence.tex) · [Offline experiment](emergence.html) · [Calculator](emergence.py) · [Checks](check_emergence.py)

Can a recurrent arithmetic modular flow ever move a local algebra strictly inside itself? The answer depends on which observations survive as the number of copies grows.

## The result

* In the finite corner of [Note 19](../modular/README.md) no proper half-sided modular inclusion with a common cyclic and separating vector exists. This holds for every faithful normal state. The recurrence proof in [Note 22](../inclusions/README.md) also applies to the ordinary product-state clock on infinitely many copies.
* Keep each rational arrow separately in a fluctuation limit and the clock still has pure point spectrum.
* Instead, measure continuous profiles of log ratios across all reduced arrows of growing height. Normalize each arrow by the square root of its source probability. The product-state correlations then give a continuous modular spectrum off the vacuum, with **the original modular time parameter**. This is a new representation.
* Plain shifts of the logarithmic labels determine a positive generator. Its translations give a proper standard half-sided modular inclusion. Relative commutants give a local net on a line. The nontrivial half-line factors have type III₁ as a consequence of the inclusion theorem.

The proof uses [Araki and Zsidó, Theorems 2.1 and 2.2](https://arxiv.org/abs/math/0412061). The one-particle construction uses the known affine standard pair described by [Longo and Witten, §2](https://arxiv.org/abs/1004.0616). The arithmetic question is how this pair arises from the measured arrows.

## What remains open

| Obligation | What the note establishes |
| --- | --- |
| A1. Construct local algebras | A construction from selected fluctuation observables. The arithmetic comparison principle has yet to select these observables. |
| A2. Recover causal order | Strict order of the right algebras and exact interval containment and disjointness. A spacetime causal cone remains open. |
| A3. Derive dimension | Residue classes give independent channels. Their number does not determine spatial dimension. |
| A4. Recover translations | The two modular groups recover the positive translation generator in units of their separation. |

Page 15 characterizes when positivity of coefficient transport fixes the generator. Page 16 shows why replication and modular covariance alone leave the choice of observations open. The finite-register estimate on page 18 controls matrix size and entry height for a list of measured moments. It supplies no factorization over the prescribed ATG sites.

## Reproduce the examples

Use Python 3.10 or later. The calculator and checks require only the standard library.

```sh
python3 emergence.py arrow 3/2
python3 emergence.py band 3 24
python3 emergence.py band 192 24
python3 emergence.py cuts 1 -0.1
python3 check_emergence.py
```

The band command fixes $1<q\le 4$ and takes the numerator limit $L$ and time $z=t\log(4)/(2\pi)$. At $z=24$ the magnitude relative to time zero is about 0.998394 for three arrows and 0.011674 for 8424 arrows. The continuum value is zero. Finite sums need not converge monotonically. The arrow command integrates the two endpoint divisibility conditions up to a finite depth and reports floating-point probabilities.

Open the HTML file locally to explore recurrence, half-line motion and the three primitive residue pairs modulo two. The numerical checks cover finite formulas and a two-level example of the ordered fluctuation limit. The manuscript contains the infinite-dimensional arguments and has not been independently peer reviewed.

## Build

The vector figure is included. Redrawing it requires ReportLab. Run these commands from this directory, skipping the first command to reuse the figure.

```sh
python3 spectrum.py
pdflatex -interaction=nonstopmode -halt-on-error atg-emergence.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-emergence.tex
```
