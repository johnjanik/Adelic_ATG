# Where does the modular current flow?

[Manuscript, 26 pages](modular-current.pdf) · [LaTeX](modular-current.tex) · [Previous phase experiment](../phase-memory/phase-memory.pdf#page=25) · [Research index](../README.md)

The [observer question](modular-current.pdf#page=2) separates three predictions. A correlation can exist in the prepared state. A specified meter can reveal it. An autonomous device would also have to form a record by its own dynamics. Only the third prediction requires a theory of how the device comes into operation.

## What the three marks share

The identity $7/5=(6/5)(7/6)$ occurs in two different arrangements of the original arithmetic preparation.

| Arrangement | Determined by the arithmetic data | What a chosen test can see |
| --- | --- | --- |
| [One record](modular-current.pdf#page=4) | Two positive-measure families of complete three-position orbits. Under the prepared group [any one position generates the full register](modular-current.pdf#page=24) on each family. | A signed equilibrium circulation. An [unread binary measurement](modular-current.pdf#page=16) exposes one edge if the prepared clock continues. |
| [Three independent records](modular-current.pdf#page=18) | The two words $100$ and $011$ span the only repeated free weight on the active register. An expectation preserving both averaged polarities [must retain the entire qubit](modular-current.pdf#page=20). | No linear exchange current between the words. A [second local pulse and parity](modular-current.pdf#page=22) reveal the phase with no joint quantum contact. |

On a complete triangle order the positions by increasing reference density. Set $H=\log\rho$ for the prepared register state and use positive vector evolution $e^{itH}$. The [current](modular-current.pdf#page=7) is

$$
J_{i\leftarrow j}=2\operatorname{Im}(\rho_{ij}H_{ji}).
$$

It runs from $1$ to the middle, on to $7/5$ and back to $1$ for the calibrated positive pulse. Each position has zero net inflow. For a binary measurement separating the third vertex from the other two, the probability difference at $i$ between opposite pulses has the sign of this current for every modular delay $0<t\le1/2$. Recording all three positions kills the first derivative. Replacing the clock by that of the disturbed state makes that state stationary.

The first positive [reversal](modular-current.pdf#page=9) lies between 2970.88806 and 2970.88807. The [original doubling calibration](../coherent-loading/coherent-loading.pdf#page=20) had only placed a positive solution for $21/20$ in $(6,3290)$. The [refined bound](modular-current.pdf#page=15) puts every solution in that bracket below 2960. The benchmark $s=140$ is an example throughout. [Pulse reversal at equal magnitude](modular-current.pdf#page=25) leaves the original preparation debit unchanged. A positive and a negative solution exist, possibly at different magnitudes.

## A classical comparison of three local results

After a common free average, compare preparations of strengths $\pm s$ using the same three local readout pulses of strengths $u_z$. For $A=a_{7/5}a_{6/5}a_{7/6}$ from the [previous study](../phase-memory/phase-memory.pdf#page=4),

$$
\Delta P_{\rm even}=2A\prod_z\sin(2\lambda_z u_z).
$$

Every proper marginal contrast vanishes. Separately timed quarter rotations extract the entire trace distance $2A$ of the averaged active register with a common failure outcome. A single common strength reaches [35.1994 percent](modular-current.pdf#page=23) of this distance before its first positive zero. At $s=140$ even the full distance is only $8.21\times10^{-23}$ per unconditioned trial. The cubic coefficient contains the current previously computed with a supplied three-record interaction. The initial linear transfer rate of the independent dynamics remains zero.

The sign on the single-record triangles does not establish a global sign after summing all orbits. The exact list test uses countably many domains. No finite implementation price, preferred measuring apparatus, physical time orientation or macroscopic gravitational flux is inferred.

## Reproduce the study

Use the repository layout. The necessary earlier modules are [pulse.py](../coherent-loading/pulse.py), [strong.py](../coherent-loading/strong.py), [orbit.py](../coherent-loading/orbit.py), [arithmetic.py](../direction/arithmetic.py), [energy.py](../phase-memory/energy.py), [resources.py](../resonant-trigger/resources.py) and [source.py](../local-flip/source.py).

Run from this directory with assertions enabled. The reference environment used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Liberation Sans and pdfLaTeX.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for study in baseline calibrate circulation readout separate parity
do
    python3 -B "$study.py" > "$study.log"
    cmp "$study.log" "$study.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error modular-current.tex
pdflatex -no-shell-escape -halt-on-error modular-current.tex
~~~

Last-digit output and figure fonts can vary between numerical environments.

| Program | What is checked | Saved results |
| --- | --- | --- |
| [baseline.py](baseline.py) | Recompute the full first-edge estimates at strength 6 and the height-84 union and moment bounds. | [Log](baseline.txt) |
| [calibrate.py](calibrate.py) | Use directed arm integrals, 256 domain lists, 33 retained masses, matrix Taylor bounds and interpolation to exclude the high-strength part of the old bracket. | [Margins](calibration.csv) · [Log](calibrate.txt) |
| [circulation.py](circulation.py) | Bound the derivative in the Bernstein basis, the unique zero, both orbit probabilities and currents using rational intervals. | [Derivative](bernstein.csv) · [Bounds](certified.csv) · [Log](circulation.txt) |
| [readout.py](readout.py) | Enclose the finite-delay sign coefficient. Check 720 sampled identities, reversal, gauge invariance, cyclic positions and relative generators numerically. | [Current](current.csv) · [Delay](readout.csv) · [Log](readout.txt) |
| [separate.py](separate.py) | Test exact weight multiplicities, bound the log odds and compare both contact signs, 72 phase rotations and relative entropies numerically. | [Neutral block](independent.csv) · [Log](separate.txt) |
| [parity.py](parity.py) | Enclose the common optimum by Taylor intervals and log concavity. Check the finite average, cubic derivative, all eight outcomes and proper marginals numerically. | [Contrasts](parity.csv) · [Log](parity.txt) |
| [figures.py](figures.py) | Rebuild five vector figures from the data and the pulse coefficients. | [Orders](orbit.pdf) · [Current](circulation.pdf) · [Margin](margin.pdf) · [Delay](delay.pdf) · [Parity](parity-readout.pdf) |

The continuous sign and calibration claims use directed bounds and analytic estimates. The sampled matrix comparisons are separate consistency checks.
