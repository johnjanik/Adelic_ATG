# 01.E · Can field axioms produce boundary entropy?

[14-page study](boundary.pdf) · [Proof source](boundary.tex) · [Numerical log](checks.txt) · [Previous entropy law](../second-law/README.md) · [Chiral benchmark](../README.md)

**The field axioms constrain the vacuum modular flow. They leave the area response open.** A shared arithmetic register can reproduce the modular compensation exactly in specified experiments. The selected chiral theory excludes any implementation using only matter observations in arbitrarily small neighborhoods of the two cuts.

## What has to be reproduced?

For $M_b\subset M_a$, take the same input and the same reference at both cuts. Write $\mathcal K_x$ for the one-sided modular energy change. Ask for a pair of readouts of a shared system with

$$
[S(B_b^\rho)-S(B_a^\rho)]-[S(B_b^\sigma)-S(B_a^\sigma)]
=L_{a,b}=\mathcal K_a-\mathcal K_b.
$$

This is a signed quantity. Adding the matter entropy increment gives the nonnegative relative entropy drop derived in [the preceding study](../second-law/second-law.pdf#page=2).

## Where the constructions succeed and fail

- [Pages 2–4](boundary.pdf#page=2) give a relativistic free scalar satisfying both the Wightman and Euclidean reconstruction frameworks. Its flat scalar correlations admit different curvature couplings. The wedge plane carries no independent sharp matter observable. A separate argument gives the same obstruction at the two cut points of the selected current.
- [Pages 5–8](boundary.pdf#page=5) distinguish a single output, two inherited subalgebras and a shared label with two conditional resolutions. For rational reference eigenvalues $\lambda_{x,i}$ take $D\lambda_{x,i}$ residues at cut $x$, where $D$ clears denominators. Keeping both spectral labels cancels the common entropy. With incompatible measurements, the construction uses two independently prepared inputs. It also has a trace formulation and a countable extension with variable digit lengths.
- [Pages 9–11](boundary.pdf#page=9) construct an exterior stress readout for two families whose intervening matter remains in vacuum. It uses a chosen support window and entropy conversion. No pair of fixed finite memories works uniformly at fixed mean energy. A finite, stationary ordinary vacuum entropy on the whole line is also incompatible with a single assignment to every cut.
- [Pages 12–14](boundary.pdf#page=12) compute the transverse response of a collective signed perturbation. For uniform probes the ratio on a cell is its [arithmetic measure](../../../Black_Hole_Information/horizon-test/horizon.pdf#page=3). Changing the probe profile changes the ratio. No physical transverse metric, Newton coupling or independent gravitational entropy follows from this readout.

## Numerical experiments

| Test | Result |
| --- | --- |
| [Noncommuting modular cuts](register.csv) | Keeping the shared labels reproduces the target to within $2\times10^{-15}$ nats in this run. At $t=0.2$ erasing them changes the answer from −0.04332 to −0.03104 nats. |
| [Memory bound](capacity.csv) | When a rare pulse of probability 1/1024 carries one bit of mean compensation, 16 bits per endpoint on one copy permit at most 0.05360 bits of response. |
| [Vacuum noise](variance.csv) | The high frequency variance of the two corners has logarithmic slope 0.166665 against the prediction $1/6$. |
| [Three current modes per residue](cells.csv) | At 3, 12, 24, 48 and 96 cells, the selected third has response fraction 1/3 for uniform amplitudes and 2/3 when its amplitude doubles before normalization. Maximum deviation across both signs and both profiles was below $6\times10^{-11}$. |

The finite Gaussian test uses full retained covariances across the cells. Its absolute compensation values refer to those oscillator algebras. The continuum response calculation uses the stress formula in the [earlier entropy study](../entropy/entropy.pdf#page=7). These are synthetic calculations with no statistical sampling.

## Consistency across multiple cuts

The [next study](../overlaps/README.md) makes the same intermediate state available to every comparison. It tests three noncommuting matter clocks, constructs a continuous record inside the original arithmetic factor and derives a necessary input-copy bound.

## Reproduction

Use Python with NumPy, SciPy and ReportLab. Versions in this run were 2.3.5, 1.17.0 and 4.4.9 respectively. Keep the sibling [Gaussian calculation](../second-law/current.py) in place. From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in register current_checks cells
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error boundary.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error boundary.tex
~~~

[register.py](register.py) constructs the distributions before comparing their entropies to a matrix logarithm calculation. [current_checks.py](current_checks.py) checks the signed slope, entropy continuity bound and the two-corner integral. [cells.py](cells.py) applies one collective symplectic shear and traces out the intermediate modes only on the selected cells. [figure.py](figure.py) uses the bundled ReportLab Vera fonts to draw [the comparison](experiments.pdf). The study footer identifies the version of the numerical inputs.
