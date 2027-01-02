# 01.P · Energy exchange between moving arithmetic regions

[Research note](regional-current.pdf) · [LaTeX](regional-current.tex) · [Checks](checks.txt) · [Previous study](../relational-frame/README.md) · [Chiral current](../README.md)

**A moving cut can carry a stationary current of positive graph energy and retain a Bell pair.** The reference modular inclusions admit the construction. They also admit choices with zero current. Orientation, regional support and the identification with physical time remain open.

## One prime as a moving reference for another

Use the [closed pulse](../valuation-flow/README.md) on one triple. Let $t_{ip}=(-N_{ip})_+$ be the denominator depth on arm $i$ at prime $p$. On the prepared orbits set

$$
R_p=\left|\lceil t_{3p}/2\rceil-\max(t_{1p},t_{2p})\right|,\qquad Q=R_3-R_7 .
$$

Every change in the reference depth at seven slides the regions measured at three. No trajectory is scheduled. Take consecutive pairs of residues of $Q$ modulo four, giving half weight to each of the two regions sharing a cell. The [regional algebras](regional-current.pdf#page=4) allow coherent operations inside and keep position records outside. Their conditional expectations preserve the Haar trace and the common arithmetic weight, and compose by intersection.

For this partition $F_j$ the positive energies and signed currents are

$$
H_j=\frac12\sum_q\lambda_q(I-T_q)^*F_j(I-T_q),\qquad
J_{ab}=i[H_a,H_b],\qquad
\frac{d}{ds}\langle H_a\rangle=-\sum_b\langle J_{ab}\rangle .
$$

## What survives a finite measurement?

A [42-bit instrument](regional-current.pdf#page=7) samples displacement residues at two, three and seven with overlapping amplitudes. The resulting state, averaged over the pointer outcomes, is stationary on the specified late-time algebra. The records give coarse information about the motion. Sharply measuring the cell would destroy a relevant coherence.

| Test in this state | Result |
| --- | ---: |
| [Sum of four neighbor currents](regional-current.pdf#page=9) | above $1.31\times10^{-5}$ |
| [Unwrapped energy current](regional-current.pdf#page=10) | above $4.52\times10^{-5}$ |
| [Signed transport on 64 cells](regional-current.pdf#page=11) | above $4.31\times10^{-5}$ |
| [One-copy Bell fidelity](regional-current.pdf#page=13) | above 0.5290 at over 32.22% acceptance |
| [Two-copy locally neutral fidelity](regional-current.pdf#page=13) | above 0.5375 at over 3.11% acceptance |

Current units come from the pulse. The observables weight jumps differently. All four regions have equal incoming and outgoing currents and constant mean energy. Bell measurements on the arms and current measurements can use separate repetitions. These results require one frame reading. Continuous monitoring and entanglement of the overlapping algebras themselves are separate questions.

## Limits on intrinsic selection

- The [reference weight](regional-current.pdf#page=4) preserves every such position block. Requiring the same sharp blocks to respect the actual state's modular flow would erase an [observed transition](regional-current.pdf#page=15) of magnitude above 0.256.
- A region computed only from the fully returned point has [zero asymptotic current](regional-current.pdf#page=16). Retaining the relative readings matters. Reversing their order reverses the current.
- The exact pulse has [arbitrarily long edges](regional-current.pdf#page=17). No split into position blocks of uniformly bounded diameter sums to this Hamiltonian on the unwrapped line. A cutoff at 4096 yields a controlled 24-cell neighborhood on the 64-cycle. Current measurement at fixed accuracy can use an extra initial phase calibration. The transverse precision and retained arrow heights are independent of time, while detector range remains unbounded.

## What happens as the regions widen?

The [next study](../long-wave/README.md) proves a local conservation law, bounds the fastest propagation between regions and tests the same frame reading on low-energy waves.

## Reproduction

Use Python with NumPy, ReportLab and pdfLaTeX. The scripts import [01.O](../relational-frame/), [01.N](../valuation-flow/) and the [window integrator](../../../Black_Hole_Information/direction/arithmetic.py). Keep assertions enabled. From this folder run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in bounds motion regions
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error regional-current.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error regional-current.tex
~~~

| Source | Output |
| --- | --- |
| [bounds.py](bounds.py) | [Class masses](masses.csv), [previous 49-bit instrument](current.csv), [28-bit widths](smooth.csv) |
| [motion.py](motion.py) | [Five moving references](motion.csv), angular errors and Bell bounds |
| [regions.py](regions.py) | [Neighborhood errors](range.csv), finite positive split, continuity, folding and cyclic pointer tests |
| [figure.py](figure.py) | [Moving cuts](cuts.pdf) and [current bounds](rates.pdf) |

The full-series bounds use rational enclosures before rounding. Finite matrices check the identities independently. The data compare certified lower bounds, which need not order the actual currents.
