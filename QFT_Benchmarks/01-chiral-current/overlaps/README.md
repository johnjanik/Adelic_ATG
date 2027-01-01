# 01.F · What does a third modular cut determine?

[16-page study](overlaps.pdf) · [Proof source](overlaps.tex) · [Numerical log](checks.txt) · [Previous boundary experiment](../boundary/README.md) · [Chiral current](../README.md)

**Partner-independent records exist. Modular consistency leaves their entropy response undetermined.** We compare actual states, ordinary modular phases, relative modular cocycles and reference-subtracted entropy changes. Each test has a different conclusion.

## The result on overlapping cuts

For a joint spectral label $\alpha=(i_1,\ldots,i_n)$ with full product support, let $m_x(\alpha)$ count equally weighted cells at cut $x$. Assume two cuts compare all coherent transitions that change any one of the other coordinates. Agreement of the phases at all times on all pairs, for at least three cuts, is equivalent to

$$
m_x(\alpha)=c(\alpha)a_x(i_x).
$$

This factorization depends on the specified common observables. Arithmetic weights raised to the powers zero, one and two satisfy it. For the regulated experiment their entropy responses are zero, the target and twice the target. A common global matrix construction realizes the actual overlapping algebras and consistent conditional expectations. With a single inherited trace the entropy increment in that construction vanishes. See [pp. 3–5](overlaps.pdf#page=3).

## When additional conclusions follow

| Hypotheses | Consequence |
| --- | --- |
| [Spectral labels, prescribed marginals, exact compensation on all states and a connected spectral overlap graph](overlaps.pdf#page=6) | The count ratios obey the reference law up to a common label factor and cut scales. Universal nonnegativity of matter plus record entropy also suffices in this affine model. |
| [Any fixed finite classical readouts on one copy, with affine differences of output entropies on all input states](overlaps.pdf#page=8) | After proportional effects are merged, the readouts have a single underlying measurement. This leaves freedom to split outcomes. |
| [One-copy quantum readouts, exact response for all states and a last readout restricted to the last matter cut](overlaps.pdf#page=9) | Nonzero universal compensation is impossible for a nested matrix chain. |
| [Continuous record in the original arithmetic factor](overlaps.pdf#page=10) | A moving binary partition keeps both reference and trace probabilities fixed. Different assignments to arithmetic depths change the response. Transport preserves the reference, but fails to preserve the full trace. |
| [Fixed finite input copies, normal channels from the early half-line and the original arithmetic output reference](overlaps.pdf#page=12) | No exact or arbitrarily accurate uniform response on a nontrivial interval of coherent amplitudes including arbitrarily weak vacuum mixtures at each amplitude. This uses the arithmetic depth tail and analytic continuation. |
| [Moving reference on a bounded range of cuts](overlaps.pdf#page=15) | One common Haar threshold gives compatible states on every refinement for the previous silent families. The selected exterior stress window, conversion and unbounded digit lengths are extra choices. |

## Checks

- [Three nested qubit cuts](triple.csv) have pairwise noncommuting reference logarithms. The maximum discrepancy in the transported state over 107 inputs was below $7\times10^{-16}$ in trace norm. Only reference-weighted counts pass both signs of the entropy test among the three powers.
- [Exact ranks](ranks.csv) give solution dimensions 13, 23 and 41 for three, four and five binary cuts. The two-cut comparison leaves one extra direction. The calculation also checks a different, single-copy measurement that attains the same entropy target.
- The [original corner](corner.csv) calculation integrates against both arithmetic laws and tests 4,913 paths through 17 cuts. The [copy bound](cost.csv) concerns the required initial slope for weak mixtures. With pure-branch compensation 1,024 nats and relative entropy 2,048 nats, at least 118 input copies are necessary under the hypotheses on p. 12. This is a lower bound only.

## Follow-up

The [refinement study](../refinement/README.md) allows the number of output copies to grow. It constructs compatible states with the original product reference and tests which entropy responses ATG can distinguish.

## Reproduce

Use Python with NumPy, SciPy, SymPy and ReportLab. The run used versions 2.3.5, 1.17.0, 1.14.0 and 4.4.9 respectively. Keep the sibling [arithmetic integrals](../entropy/arithmetic_check.py) in place. From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in triple labels corner
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error overlaps.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error overlaps.tex
~~~

[triple.py](triple.py) builds the actual probability tables before computing their entropies. [labels.py](labels.py) checks the linear systems over the rationals and a randomized one-copy readout. [corner.py](corner.py) evaluates depth moments and the composition of the channels. [figure.py](figure.py) draws the [comparison](experiments.pdf) from the tables. The PDF footer identifies the numerical inputs.
