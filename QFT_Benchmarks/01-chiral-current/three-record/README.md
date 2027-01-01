# 01.L · Overlapping modular inclusions and a three-record current

[Research note](three-record.pdf) · [LaTeX](three-record.tex) · [Checks](checks.txt) · [Previous study](../flux/README.md) · [Chiral current](../README.md)

**Overlap alone does not generate a signed neutral current.** Let the observed records be $A,B,C$ and the equilibrium state be the product $\sigma$. If the actual joint modular group preserves the full regions $AB$ and $BC$ and both have their equilibrium states, the unique faithful extension in the arithmetic factor is $\sigma$. For these finite regions, forward inclusion already implies invariance.

If only the regional states and their own clocks are specified, the [previous pulse](../flux/README.md) admits the entire family $\rho_\delta=\sigma(1+\delta F f(B)f(C))$ for $|\delta|<1$. The flag $F$ is fair and the outer level test $f$ is centered. Every proper subsystem has the equilibrium state. The two signs of $\delta$ give opposite shifts in agreement probability at equal information cost. Each state is stationary for the reference clock. Its own joint clock changes with $\delta$.

## Generation, detection and direction

| Test | Result |
| --- | --- |
| [Overlapping regions](three-record.pdf#page=3) | The modular actions agree on generating algebras, so their cocycle is central. We examine the remaining freedom outside a factor. |
| [Dynamics on the observed records](three-record.pdf#page=6) | A marked-energy conserving Hamiltonian and jumps each confined to a proper subset cannot uniquely select a faithful stationary state with these marginals. The finite matrix proof allows noncommuting states. A separate proof treats the arithmetic density directly. |
| [Actual joint clock](three-record.pdf#page=9) | The doubling arrow sees the sign through a two-time measurement. Every fixed test confined to one proper region has zero first derivative at equilibrium. Coupling the two overlapping tests gives a linear response. |
| [Driven stationary example](three-record.pdf#page=12) | With a spare record, tags, memory and fresh spins, a fixed sum of pair interactions builds the correlation. The observed proper marginals remain at equilibrium throughout. |
| [Independent outputs](three-record.pdf#page=16) | With fresh cells and independent exponential residence times the response keeps its sign at all positive rates for fixed nonzero coupling signs. The note also evaluates a previously computed arithmetic phase as an input. |
| [Controlled preparations](three-record.pdf#page=18) | Two scheduled protocols attain $\delta=\pm1/2$ with a paid input. |
| [Overlapping histories](three-record.pdf#page=20) | For a stationary sequence of pairwise independent fair signs the absolute consecutive triple moment is at most $1/2$. An eight-state construction attains both extremes. |

At unit couplings and replacement rate, a spin with $Y$ polarization $p=+1/2$ gives $\delta_\infty=-0.04790985462$. Feeding an extracted triple to the previous comparator at pulse strength 1000 shifts its active agreement probability by $-1.39945\times10^{-10}$. Reversing the polarization reverses both signs. Each incoming spin costs 0.130812 nats relative to the neutral trace. The observed triple stores about $1.20\times10^{-10}$ nats. A maintained marginal and a stream of independent outputs have different budgets.

The auxiliary systems, oriented couplings and refresh process are explicit model choices. Equilibrium on proper subsystems refers to the three observed records. The results concern the finite arithmetic geometry and its specified extensions. They do not establish physical energy transport or a preferred sign in continuum field theory.

## Can the original pulses generate the coupling?

The [next study](../marked-transfer/README.md) derives the five coefficients on one sector, measures the direct order response and finds how a repeating source changes the ambient state. The original flag assignment and a stationary closed supply remain unresolved by these couplings.

## Reproduction

Use Python with NumPy, SciPy, SymPy and ReportLab, plus pdfLaTeX. Keep assertions enabled. The calculation imports [the arithmetic stream](../flux/stream.py), [table helpers](../flux/crossings.py), [pulse](../replenishment/pulse.py) and [window integrator](../../../Black_Hole_Information/direction/arithmetic.py). It reads the [independent-mark phase](../../../Black_Hole_Information/modular-current/independent.csv). From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in signclock assembly coherent sliding rigidity autonomous couplings
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error three-record.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error three-record.tex
~~~

| Calculation | Output |
| --- | --- |
| [Modular response](signclock.py) | [Conditional amplitudes](clocks.csv) |
| [Reversible permutation](assembly.py) and [coherent gates](coherent.py) | [Permutation path](path.csv) and [intermediate angles](coherent.csv) |
| [Stationary sequence](sliding.py) | [Doubled transition matrix](transition.csv) |
| [Entropy contraction and central example](rigidity.py) | [Numerical residuals](checks.txt) |
| [Renewed spin](autonomous.py) and [general couplings](couplings.py) | [Polarization response](response.csv), [time evolution](transient.csv) and symbolic identities checked in the scripts |
| [Figures](figure.py) | [Clock sensitivity](detector.pdf) and [stationary bias](steady.pdf) |
