# 01.Q · Long wavelengths and the arithmetic cone

[Research note](long-wave.pdf) · [LaTeX](long-wave.tex) · [Checks](checks.txt) · [Previous study](../regional-current/README.md) · [Chiral current](../README.md)

**Broad detectors see a local energy current. Waves prepared near zero energy slow down.** The same arithmetic weights determine both results. The resulting quadratic form can support a wave equation, but the pulse and the reference modular inclusions alone leave the choice of physical dynamics open.

## Two experiments with the same pulse

Use the full [three-arm generator](../valuation-flow/README.md) $h$ and the [moving coordinate](../regional-current/README.md) $Q=R_3-R_7$. Time here is pulse time. The reference modular group fixes the position measurements.

| Test | Result |
| --- | --- |
| [Widen the region by a factor of $L$](long-wave.pdf#page=3) and observe at time $tL$ | For $\lvert t\rvert\le20$ and test functions bounded by one with Lipschitz constant at most one, omitting all reduced marks with either part above 4096 costs less than $8.87\times10^{-7}$ in operator norm. The remaining jumps span at most 11 cells. |
| [Follow the original state](long-wave.pdf#page=4) | The limiting energy and current satisfy the weak continuity equation. Each Fourier velocity carries its share of the energy. |
| [Read the frame once](long-wave.pdf#page=5) and then test the stationary state | The unwrapped current exceeds $4.52\times10^{-5}$ after the 42-bit readout. A separate ordered correlation at period 256 and scaled delay 20 has imaginary part above 0.0207. |
| [Find the fastest onset](long-wave.pdf#page=7) over all starting regions | The sharp speed in $Q$ lies between 0.01804 and 0.02066 levels per pulse time. Outside every slightly larger cone the propagator decays exponentially with the excess separation. |
| [Prepare a state of energy at most $E$](long-wave.pdf#page=10) | The maximal folded group speed is at most $2\sqrt{0.012528E}$. The energy-weighted directional velocity falls as $O(E^{3/2})$. |
| [Scale momentum as $k/L$](long-wave.pdf#page=12) | These envelopes freeze at time $tL$. At time $tL^2$ they obey a local Schrödinger equation with instantaneous tails. |

The first bound is uniform in $L$. A slowly increasing cutoff makes the error and the scaled jump lengths tend to zero together. The estimates concern smooth energy measurements and localized effects. The earlier regional algebras have a shared exterior diagonal. They do not yet define a relativistic field net.

## What kind of geometry emerges?

For a mark $q$ write $\nu(q)$ for its prime exponents and $\lambda_q$ for its arithmetic weight. For the full pulse, the directional speed $c(u)=\sup_\theta |u\cdot\nabla h(\theta)|$ fails the [parallelogram identity](long-wave.pdf#page=8) in the directions $(1,0)$ and $(0,10)$ at primes three and seven. The ratio exceeds 1.198. The sharp front cannot be the ellipsoid of a single quadratic metric in these coordinates. Larger quadratic bounds remain possible.

At low energy a different result holds. Write $K_E$ for the closed convex hull of velocities with $h\le E$. In the Hilbert space of prime coordinates, with unit ball $\mathbb B$,

$$
\frac{K_E}{2\sqrt E}\longrightarrow \mathsf A^{1/2}\mathbb B,\qquad
\mathsf A[u]=\sum_{q>1}\lambda_q\big(u\cdot\nu(q)\big)^2
\asymp\sum_p p^{-3}u_p^2 .
$$

The [limit](long-wave.pdf#page=11) has infinitely many axes and a strictly negative mixed coefficient at three and seven. The **shape** survives rescaling. The original speeds go to zero. The [diagonal preparation](long-wave.pdf#page=15) assigns spectral weight below $10^{-61}$ to $h\le1.15\times10^{-11}$. In the outgoing sectors the original pointer also imposes a floor above 0.000427 on the mean energy after measurement.

A [graph Dirac operator](long-wave.pdf#page=16) with gradient $d$ satisfying $d^*d=h$ gives a wave equation with this ellipsoid as the cone in each finite projection. A [graded family](long-wave.pdf#page=17) has identical position commutators and identical regional energies on the original vertices, yet can change linear low bands into quadratic ones. This tests how much the measured geometry fixes. The graph construction has no established identification with the calibrated self-dual adelic Dirac operator. A common wave dynamics for independent matter probes remains to be derived.

## Discussion

[How might fields and spacetime emerge together?](fields-and-spacetime.md) considers a possible three-dimensional response of two coupled modes and tests the idea against the protected arithmetic qubit.

The [Weyl doublet benchmark](../../12-weyl-doublet/README.md) develops this proposal with overlapping arithmetic contacts. It tests the rank and propagation of the modular response with and without an unobserved path.

## Reproduction

Use Python with NumPy, SciPy and ReportLab, plus pdfLaTeX. Keep assertions enabled. The scripts use [01.P](../regional-current/), [01.O](../relational-frame/), [01.N](../valuation-flow/) and the [window integrator](../../../Black_Hole_Information/direction/arithmetic.py). From this folder run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in cone scales verify
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error long-wave.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error long-wave.tex
~~~

| Source | Results |
| --- | --- |
| [cone.py](cone.py) | [Six directional bounds](cone.csv), [parallelogram and mixed term](separation.csv) |
| [scales.py](scales.py) | [Cutoff errors](locality.csv), [finite responses](response.csv), [low-energy probabilities](rarity.csv) |
| [verify.py](verify.py) | Matrix identities and illustrative [full front](outline.csv) and [projected ellipsoid](tangent.csv) |
| [figure.py](figure.py) | [Comparison of fronts](fronts.pdf) and [ordered response](readings.pdf) |

The proofs use the full infinite series. The numerical certificates use outward bounds before rounding to CSV. The sampled front and finite matrix tests are independent illustrations. The cost of preparing the low-energy states and the cost of coherently implementing a long delay remain open.
