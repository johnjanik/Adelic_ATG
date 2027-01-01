# 01.H · Matched microscopic pairs and the arithmetic pulse

[Research note](matched-pairs.pdf) · [LaTeX](matched-pairs.tex) · [Checks](checks.txt) · [Previous study](../refinement/README.md) · [Chiral current](../README.md)

**The existing arithmetic interaction supplies a level comparison. The replicated inclusions leave the required microscopic conversion open.** One allowed record has nine shared input alternatives and ten required outputs. A separate classical controller recovers the limiting entropy response from equality tests and exchanges without knowing the input probabilities.

## Three questions with different answers

| Question | Answer and scope |
| --- | --- |
| Can one exchange matched levels? | [Yes on aligned binary marks](matched-pairs.pdf#page=4). The opposite-arrow exchange squares to the unequal-level projection. A unitary assembled from it swaps the levels and preserves the addresses. |
| Must two mixed matches supply every like match? | [No](matched-pairs.pdf#page=5). Four finite cells of one arithmetic triple suffice to obstruct the comparison at every fixed refinement. The [missing record](coverage.pdf) survives even with a control that covers all nine available alternatives. |
| Can the entropy be recovered by another experiment? | [Yes for a measured binary signal](matched-pairs.pdf#page=17). Pair opposite disagreements between two independently prepared banks and swap only the second bank. Every occupation sector is retained. The controller and the choice to discard its history are additional operations. |

## A different way to determine the weights

In the [finite spectral model](matched-pairs.pdf#page=6), define

$$
\Omega_i=\log \frac{m_y(i)\lambda_x(i)}{m_x(i)\lambda_y(i)}.
$$

A simultaneous boundary and matter transition from label $i$ to $j$ at one cut and the reverse at another has modular frequency $\Omega_j-\Omega_i$. A connected graph of such nonzero stationary transitions forces the desired entropy response on the resolved family. The bare level exchange can survive even when the needed joint transition averages to zero. A bound on the commutator is useful only with a lower bound on the strength of the transitions.

## Quantitative controls

- [Collective conservation](matched-pairs.pdf#page=8) changes the extra shared-copy price from $\log_2(10/9)$ to $\log_2(9/8)$ bits per block for the binary example when only total occupation is conserved. Requiring independent conservation within each block gives $\log_2(5/4)$. The unrestricted sector selectors in these calculations need not be available as physical gates.
- [Conservation of the full histogram](matched-pairs.pdf#page=9) gives a uniform bound on entropy error. A single sum of marked charges can miss a rare label.
- [The original pulse](matched-pairs.pdf#page=11) preserves total five-adic valuation. For the example with opposite assignments of valuation to level, both uncharged ranks equal four. After 256 blocks the trace distance from the desired conditional state is at least 0.96476 for uniform cells in a closed experiment. [Fresh matter](matched-pairs.pdf#page=12) can carry charge and must be accounted for.
- [Preserving both states](matched-pairs.pdf#page=13) fixes total depth. On the previous 192-cell arithmetic signs, the two matched events can have identical counts but distinct depth laws even when both microscopic records are duplicated.
- [Matching disagreements](matched-pairs.pdf#page=18) gives 0.162363 of the target 1/6 bit at 2,048 sites per bank with signal probability 1/2 and reference probability 2/3. The limit is uniform over signal probabilities for this fixed reference. The controller operates on classical records. This calculation gives no coherent recovery of arbitrary quantum inputs and no area law.

## Follow-up

The [autonomous alignment study](../autonomous-alignment/README.md) replaces the comparison schedule with a time-independent open process. It checks the energy and information budgets, and distinguishes an unchanged physical input from a comparison with its earlier value.

## Reproduce

Use Python with NumPy and ReportLab, plus pdfLaTeX. The checks use integer and rational counts, floating point phase integrals, binomial sums and arithmetic shell sums. From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in exchange rates charges depth alignment
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error matched-pairs.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error matched-pairs.tex
~~~

| Calculation | Data |
| --- | --- |
| [Level exchange and conditional clocks](exchange.py) | [Clock ratios](clocks.csv) |
| [Sector rank ratios](rates.py) | [Collective price](rates.csv) |
| [Valuation controls and fresh resources](charges.py) | [Reachable mass and error](charges.csv) |
| [Arithmetic depth integrals](depth.py) | [Four and eight arms](depth.csv) |
| [Two-bank feedback](alignment.py) | [Contrast and entropy](alignment.csv) |
| [Figures](figure.py) | [Microscopic coverage](coverage.pdf) · [Rates and distance](experiments.pdf) |
