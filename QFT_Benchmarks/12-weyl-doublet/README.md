# 12 · A Weyl crossing in an arithmetic modular clock

[Research study](weyl-doublet.pdf) · [LaTeX](weyl-doublet.tex) · [Weyl review](../../atg/weyl-points-review.md) · [Previous discussion](../01-chiral-current/long-wave/fields-and-spacetime.md) · [Benchmarks](../README.md)

**An arithmetic preparation can produce a propagating complex doublet with a rank-three modular response.** This is an existence result for a specified experiment. The same state has a constant spectral gap on the algebra retaining one more record. The current framework leaves the choice between these observations open.

## How the crossing arises

Use the [original simultaneous contacts](../01-chiral-current/marked-transfer/README.md) and [full translations](../01-chiral-current/valuation-flow/README.md) on seven arms, with an eighth arm in the arithmetic window. Four paths share a two-level sector. A fifth contact accumulates a signed phase through a shared arm. All five use the original weights. The preparation strength $s=140$ already appeared in the [reservoir study](../01-chiral-current/replenishment/README.md). The wave evolves in the modular time of the resulting state.

1. [Divisibility](weyl-doublet.pdf#page=5) leaves exactly two addresses on an event of probability above 6.52%. The conditional probabilities are $4/13$ and $9/13$ under the arithmetic state, and equal under the trace.
2. [Retaining every path](weyl-doublet.pdf#page=7) keeps the log-density splitting fixed at $\log(9/4)$. Omitting one middle arm averages over its Fourier angle before the modular logarithm is taken. This defines a different clock on a specific subalgebra.
3. [Three remaining paths](weyl-doublet.pdf#page=8) cancel when $1+e^{i\alpha}+e^{i\beta}=0$. The real and imaginary parts give two independent directions. The original dressing of the fifth contact gives the third through a detuning $z$ involving all prime angles.
4. At cancellation the last equation is $z^2+\cos(2s\lambda_{3/2}\sqrt{1+z^2})=0$. At $s=140$ the positive root lies between 0.06725 and 0.06726. The [full-series bounds](weyl-doublet.pdf#page=9) establish two preimages of each signed root in the angle at three, whatever the other prime angles.

## Predictions and controls

The following statements concern the relative modular generator on the retained transfer algebra. $N(E)$ is its normalized Haar and matrix trace count for energies of magnitude at most $E$.

| Preparation strength | Spectrum near zero | Small-$E$ count |
| --- | --- | --- |
| $139.8\le s<s_c$ | Gap | Zero for small enough $E$ |
| $s_c=\pi/(4\lambda_{3/2})=139.9133827\ldots$ | Two linear directions, one quadratic | Order $E^{5/2}$ |
| $s_c<s\le140.01$ | Eight transverse simple crossings per section | Order $E^3$ |

The [orientation test](weyl-doublet.pdf#page=12) gives four positive and four negative degrees. On $139.99\le s\le140.01$ the absolute response determinant exceeds $4.6\times10^{-7}$. The leading scalar tilt vanishes. [Wave packets](weyl-doublet.pdf#page=15) converge to an anisotropic Weyl wave with error of order $1/L$ at modular time $tL$ for bounded scaled momenta. The third direction here is transverse to an infinite family of prime parameters.

**Which amplitudes propagate?** The [clock relative to the trace](weyl-doublet.pdf#page=13) acts on two-component columns. Ordinary modular conjugation on a two-level algebra acts on the scalar and three Pauli components. A [separate measurement](weyl-doublet.pdf#page=14) uses an inactive arithmetic address to realize the column as two observable transitions. A chosen residue split balances their carrier frequency.

**What remains open?** The calculation supplies the overlapping contacts, the window placement and the omitted arm. Two observers omitting different arms have a [common transfer algebra](weyl-doublet.pdf#page=17) with response rank at most two. Propagation in transfer indices, a cubic count and an oriented crossing do not establish three physical spatial dimensions, a universal cone, a physical Fermi energy, or fermionic statistics. The construction starts with complex quantum mechanics. The cost of sharply preparing the sector and observing long modular evolution also remains open.

## Do independent probes share a cone?

[Study 12.B](common-cone/README.md) strengthens the overlap test. When the omitted paths differ the common relative generator has a uniform gap of at least $\log(1.05)$ in absolute value. A symmetric alternative ties the two-level transition to a residue of the fifth transfer. Two choices have equal quadratic kinetic forms and opposite chirality at the same crossing, while their intersection loses the transition. The [Dirac comparison](common-cone/common-cone.pdf#page=16) shows why a fixed calibrated energy cutoff cannot select these modular packets in the regular realization.

## Reproduce

Use Python with NumPy, SciPy and ReportLab, and a LaTeX installation with pdfLaTeX. Keep the repository layout for the [arithmetic window integrator](../../Black_Hole_Information/direction/arithmetic.py). Run in a writable copy with assertions enabled.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
python3 -B series.py > series.txt
python3 -B exclusion.py > exclusion.txt
python3 -B verify.py > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error weyl-doublet.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error weyl-doublet.tex
~~~

| Script | Output |
| --- | --- |
| [series.py](series.py) | [All-mark derivative bound](series.csv) and [mass bounds](series.txt) |
| [exclusion.py](exclusion.py) | [Bernstein enclosures](exclusion.csv) and [root checks](exclusion.txt) |
| [verify.py](verify.py) | [Matrix checks](checks.txt), [degrees](nodes.csv), [propagator error](packet.csv), [threshold](threshold.csv) |
| [figure.py](figure.py) | [Paths](paths.pdf), [crossing transition](transition.pdf), [charges](degrees.pdf) |

The first two scripts use rational comparisons before rounding displayed numbers. The matrix test uses a finite section, 64 hidden phases and numerical solid angles. Its sampled propagator error checks a single scaled momentum. The proof of the packet estimate and the all-prime count is in the manuscript.
