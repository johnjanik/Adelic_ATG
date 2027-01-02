# 12.B · Can two probes share a modular cone?

[Research study](common-cone.pdf) · [LaTeX](common-cone.tex) · [Original doublet](../README.md) · [Dirac calibration](../../../atg/diagonal/atg-diagonal.pdf) · [Regular representation](../../../atg/variation/atg-variation.pdf)

**Two probes can share a rank-three wave if they resolve the same transfers near the same crossing.** The pulse, modular state and calibrated operator leave that agreement open. All results here concern dimensionless modular time and arithmetic transfer coordinates.

## What two probes see in common

The calculation fixes the original eight arms and preparation strength $s=140$. Probes are observation algebras inside one transfer algebra. Restrict the state to their intersection before taking its logarithm. The generator is relative to the trace. Ordinary modular conjugation on a matrix fibre also has stationary directions.

| Observation | Result |
| --- | --- |
| Every path, or permutation-invariant observables of the full preparation | Fixed log-density splitting $\log(9/4)$ |
| Both probes omit the same path | Eight crossings per section, four of each orientation |
| Probes omit different paths | [Common gap](common-cone.pdf#page=5) of at least $\log(1.05)$ in absolute relative modular energy, stable under further loss retaining the bit projections |
| Symmetric selection of individual path transfers with every fifth translation retained | [Classification](common-cone.pdf#page=9) gives a gap whenever a bit transition survives |
| Both use the same [three-element residue rule](common-cone.pdf#page=10) | A local rank-three wave without singling out a lost arm |
| Opposite residue rules | Equal quadratic kinetic forms and opposite local degrees at the same point. Their common two-level algebra is abelian |

For the last two rows we chose $\chi(q)=\nu_2(q)+\nu_3(q)+\nu_7(q)\bmod 3$. A lower-to-upper transition is visible only when its fifth transfer has $\chi(q)=+1$ or $-1$, according to the selected rule. The pulse weights stay fixed. This is an example of an observation, with no claim that dynamics enforces the character or sign.

## Which cone?

With $J$ the derivative of the Pauli part of the relative generator, the limiting wave equation has coefficient matrix $Q=J^\top J$. A reflection changes chirality while preserving $Q$. The [two sign choices](common-cone.pdf#page=11) realize precisely this ambiguity.

Even with identical path loss, [two points of the same oriented branch](common-cone.pdf#page=15) have a speed ratio above 1.67 in the fixed prime-three direction. The measured detuning gives a common formula for the dispersion. Its differential along additive prime angles varies. A common upper speed bound would impose a weaker condition than equality of characteristic cones.

In the [regular embedding](common-cone.pdf#page=16) a packet of shrinking modular energy loses all its mass in any fixed calibrated Dirac energy window on a participating arm. This tests a direct identification of the two spectra. A collective kinetic Hamiltonian or a physical calibration of transfer distance would require a separate argument.

## Reproduce

Run in this directory with assertions enabled, NumPy, SciPy, ReportLab and pdfLaTeX. Keep the parent study and [arithmetic window integrator](../../../Black_Hole_Information/direction/arithmetic.py) in their repository locations.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
python3 -B overlap.py > overlap.txt
python3 -B marks.py
python3 -B witness.py > witness.txt
python3 -B simulate.py > samples.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error common-cone.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error common-cone.tex
~~~

| Calculation | Outputs |
| --- | --- |
| [Rational polarization bounds](overlap.py) | [Two omissions](overlap.csv), [symmetric restrictions](masks.csv), [bounds](overlap.txt) |
| [Outward rounding of the original coefficients](marks.py) | [303 groups through numerator 320](marks.csv) |
| [Full-series tests](witness.py) | [Speed intervals](speeds.csv), [tail and contraction bounds](witness.txt) |
| [Finite matrix tests](simulate.py) | [Checks](samples.txt), [crossings](linked.csv), [winding](winding.csv), [speeds](sections.csv), [phase samples](averages.csv) |
| [Plots](figure.py) | [Common polarization](gap.pdf), [opposite turns](turns.pdf) |

The finite matrix checks use the same coefficient table. The full-series conclusions use rational enclosures and the tail estimates in the paper. The calculation leaves finite preparation cost, spatial localization and an independent physical matter model open.
