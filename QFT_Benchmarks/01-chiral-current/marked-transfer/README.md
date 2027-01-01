# 01.M · Polarization and the cost of renewal

[Research note](marked-transfer.pdf) · [LaTeX](marked-transfer.tex) · [Checks](checks.txt) · [Previous study](../three-record/README.md) · [Chiral current](../README.md)

**The original marked pulses generate a signed neutral polarization and a measurable coupling to order.** The preparation does not require the earlier flag assignment. A fixed number of arms cannot supply a steady stream of biased spins at bounded strength per encounter in the finite window or with unlimited real depth and fixed compact finite coordinates. Extending the middle arm to the full finite adèles gives a repeating signal by driving its modular Hamiltonian toward minus infinity.

## Three tests of the coupling

| Experiment | Result at strength 1000 |
| --- | --- |
| [Two triples on four arms](marked-transfer.pdf#page=3) | The relative phase of two paths is $\exp[-2i\varepsilon\log^2(6/5)]$. At positive dressing the selected neutral pair has mean $Y=-0.0019137562$. Its contribution per original four-arm preparation is $-3.83741\times10^{-13}$. |
| [Four triples on nine arms](marked-transfer.pdf#page=6) | On a thirteen-state orbit the modular commutator yields all five terms in one sector of the preceding two-qubit model. The bare pulse gives an order slope of $4.69021\times10^{-6}$ per unit input polarization, with 31.45% loss from the unpolarized code. |
| [Three marks on one middle](marked-transfer.pdf#page=9) | Keeping the $100,011$ pair coherent versus recording its order changes the final order mean by $-2.27966\times10^{-19}$ per raw input. All middle positions enter the calculation. |

The order response and the three-mark signs are certified throughout $0<s\le3290$ by [polynomial bounds](marked-transfer.pdf#page=11). Translating the first experiment's spin onto the second experiment's code would require an interface. The first unit digit sign at three remains odd under a symmetry of the original pulse controls. The data do not force its assignment to a receiver.

## Renewal

The [entropy bound](marked-transfer.pdf#page=12) applies to distinct outputs even when correlated. For a regular seed on $m$ persistent arms with full real depth and fixed finite lattices, the total information delivered to neutral ports is at most $F_1+m\log(1+CS/m)+m$ nats for total absolute pulse strength $S$. Every fixed normal seed gives zero asymptotic mean square polarization at subexponential $S$.

In the [full ambient extension](marked-transfer.pdf#page=14) a single middle arm and fresh equilibrium outer partners yield independent neutral readouts with pooled mean $-2.08052\times10^{-10}$ per raw contact at the same strength. The state of the middle arm has no stationary normal law. The product formula implies linear negative valuation drift at some prime. This example assumes a different domain for the middle arrows, a stream of outer records, an overlap and a readout. Its repetition depends on an unbounded resource.

## What if no new outer arms arrive?

The [closed valuation study](../valuation-flow/README.md) uses a single product preparation, keeps all three arms and follows the spreading valuations. It gives an entanglement witness and a resource bound for distinct outputs.

## Reproduction

Keep assertions enabled. Use Python with NumPy, SciPy, SymPy, mpmath and ReportLab, plus pdfLaTeX. The scripts import the [pulse definitions](../replenishment/pulse.py) and [directed window integrator](../../../Black_Hole_Information/direction/arithmetic.py). Run from this directory.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in cube certify square order renewal
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error marked-transfer.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error marked-transfer.tex
~~~

| Program | Results |
| --- | --- |
| [Shared marks](cube.py) | [Middle masks](masks.csv) and [responses](response.csv) |
| [Interval proof](certify.py) | [Exact calculation with rounded coefficients for display](bounds.csv) |
| [Four-arm square](square.py) | [Conditional and raw probabilities](square.csv) |
| [Order orbit](order.py) | [Graph](edges.csv), [sign certificate](order-bounds.csv) and [order response](order.csv) |
| [Renewal](renewal.py) | [Conditional depth steps](walk.csv) and budget tests |
| [Plots](figure.py) | [Polarization](polarization.pdf) and [transfer](transfer.pdf) |
