# 01.O · Relational frames and local energy

[Research note](relational-frame.pdf) · [LaTeX](relational-frame.tex) · [Checks](checks.txt) · [Previous study](../valuation-flow/README.md) · [Chiral current](../README.md)

**The three denominator records can follow the closed pulse while retaining an entangled pair.** The marked action and integral lattice supply the arithmetic labels. The [transverse metric](../../../atg/transverse/atg-transverse.pdf#page=2) makes the denominator tests inexpensive. The geometry alone leaves the choice of frame, pointer and physical time open.

## Following the valuations

At each prime the displacement adds $(d,d,-2d)$ to the initial nonnegative valuations. With current denominator depths $t_i=(-N_{ip})_+$ use

$$
\hat d_p=\lceil t_3/2\rceil-\max(t_1,t_2).
$$

This is the nearest admissible exponent to zero for an integral return. The [all-prime error](relational-frame.pdf#page=4) has mean below 1.934 in the sum of absolute exponent errors weighted by natural log primes, uniformly in pulse time. The coupled displacement describes single-time position statistics. Reading a sharp trajectory would change the quantum experiment.

* [Exact arithmetic coordinates](relational-frame.pdf#page=4) exist almost surely on the preparation. No uniformly Lipschitz exact clock exists on the full chart.
* [A finite frame](relational-frame.pdf#page=16) uses 49 bits per triple to track displacements modulo 128 at two and three. Circular errors of at most 15 and 5 levels hold simultaneously with probability above 99.5% in the position law.
* [An absolute displacement report](relational-frame.pdf#page=5) requires increasing memory for bounded error. Physically applying the inverse move requires growing rational height. Even the finite measurements span unbounded positions.

## Entanglement with the frame read

The [pointer](relational-frame.pdf#page=6) groups the two forward levels at three and uses a width-seven sine amplitude at two. The third arm supplies an eight-outcome phase report. The following are lower bounds in the stationary limit, averaged over the frame reports. All rational marks are included. The first two rows require no early conditioning.

| Test | Acceptance exceeds | Certified witness |
| --- | ---: | --- |
| [One triple](relational-frame.pdf#page=8) | 32.22% | Bell fidelity above 0.5102 |
| [Two triples with locally neutral axes](relational-frame.pdf#page=9) | 3.11% | Bell fidelity above 0.5160 |
| [Two triples with early unit flags](relational-frame.pdf#page=10) | 1.980% | CHSH above 2.0261 |
| [Two flagged links with assigned roles](relational-frame.pdf#page=10) | 0.0392% | GHZ fidelity above 0.5131 |

Neutrality uses a common modular clock for the copies at each site. The finite witnesses have bounded transverse Lipschitz constants and rational heights, and need additional fixed reports beyond the frame. They give late-time statistics with one final readout. A bound on physical range, an elementary circuit budget and stability during continuous monitoring remain open. The [single-triple separability theorem](relational-frame.pdf#page=11) concerns only the specified algebra of valuation tails and bare shifts.

## Energy

The generator normalized at its spectral infimum has a [positive density and a continuity equation](relational-frame.pdf#page=12) on the graph of joint configurations. The frame measurement alone [preserves its limiting distribution](relational-frame.pdf#page=14) after averaging over reports. A [finite initial calibration](relational-frame.pdf#page=15) suffices to approximate mean energies of denominator regions uniformly in time.

An [additive energy obstruction](relational-frame.pdf#page=13) applies to this full pulse. If a sum of separate semibounded arm Hamiltonians is exactly conserved as an operator, each arm Hamiltonian is conserved individually. Positive energy exchange would need a different localization, interaction terms or a different dynamics. Physical spacetime energy has yet to be derived.

## What if the regions overlap?

The [next study](../regional-current/README.md) uses two moving prime depths to define overlapping cuts. It derives a nonzero circulation from positive regional energy operators, checks unwrapped transport and identifies the limits of modular and spatial localization.

## Reproduction

Use Python with NumPy and ReportLab, then pdfLaTeX. Keep the neighboring [valuation calculations](../valuation-flow/README.md) and [directed integrator](../../../Black_Hole_Information/direction/arithmetic.py) in place. To recheck the inherited all-mark sign estimate run the preceding study’s [spectrum script](../valuation-flow/spectrum.py) from its directory. From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in tracker bell neutral energy disturbance cyclic
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error relational-frame.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error relational-frame.tex
~~~

| Source | Calculation |
| --- | --- |
| [tracker.py](tracker.py) | [Window moments](seed.csv), ambiguity probability and tracking bound |
| [bell.py](bell.py) | [Fidelity and precision](readout.csv), finite phase analyzer |
| [neutral.py](neutral.py) | Logical projection, CHSH and three-site fusion |
| [energy.py](energy.py) | [All-mark energy interval](scale.csv) and finite graph diagnostic |
| [disturbance.py](disturbance.py) | Overlaps under both signs of motion |
| [cyclic.py](cyclic.py) | Finite phase reports and wraparound errors |
| [figure.py](figure.py) | [Fidelity plot](tradeoff.pdf) |

The reported bounds use rational inequalities before rounding. Matrix checks, finite enumerations and the graph simulation complement the proofs in the note.
