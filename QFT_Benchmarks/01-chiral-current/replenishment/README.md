# 01.J · Can the arithmetic pulse replenish its reservoir?

[Research note](replenishment.pdf) · [LaTeX](replenishment.tex) · [Checks](checks.txt) · [Previous study](../autonomous-alignment/README.md) · [Chiral current](../README.md)

**The original pulse can generate neutral coherence when two interactions share an arm. A finite closed device cannot export a sustained alignment signal while restoring its resources.** The exchange that counts as correcting an independent retained record remains unspecified.

The arithmetic state is $\psi$ and the trace is $\tau$. The input to one pulse is $\psi\otimes\tau\otimes\psi$. The pulse conserves the sum of the three $\psi$ modular energies. The middle arm already carries $D(\tau\Vert\psi)=0.0563133113895$ nats of resource against that reference. Running the modular flow of the prepared state alone leaves it stationary.

## Results

| Experiment | Consequence |
| --- | --- |
| [Two simultaneous terms sharing one trace arm](replenishment.pdf#page=4) | With the overlap specified, the fixed sum of the two original generators favors the symmetric state of two equal-energy words for every nonzero strength on a resolved $6/5$ sector. The position orders stay equally probable. |
| [Two successive pulses](replenishment.pdf#page=5) | The two outgoing records have neutral coherence and a preference for one temporal order. Reversing the route reverses that preference. The route is supplied. |
| [Reuse with fresh equilibrium partners](replenishment.pdf#page=7) | The middle arm converges to $\psi$ in relative entropy at every fixed nonzero strength. Prime divisibility tests show there is no uniform spectral gap. |
| [Entropy of the full stream](replenishment.pdf#page=9) | The marked energy of that arm drops by 0.11869252 nats, its entropy by 0.06237921 nats. All output divergences and correlations together receive at most 0.05631331 nats. |
| [Contact with retained data](replenishment.pdf#page=11) | Two real neutral contacts with identical position transition probabilities send the same odd phase signal in opposite directions. The prepared sign can pay for a bias. |
| [Many independently pulsed triples](replenishment.pdf#page=13) | With addresses retained and unrestricted collective control at fixed total rational charge, the exact asymptotic information rate is an infimum over multiplicative weights. Its weak-pulse coefficient lies between $4.0650635$ and $4.0650962$ times $10^{-8}$ nats. |
| [Finite strength](replenishment.pdf#page=18) | At $s=140$ the infimal supply lies between 741.87 and 2316.02 raw triples per aligned position under those controls. With only the accepted doubling signs at the separate $x=1/81$ calibration, the necessary rate exceeds $3.08\times10^{10}$ raw triples per position. |

A retained blank bank with upper probability $2/3$ requires at least 0.918296 bit per position as its mismatch vanishes. That cost differs from the entropy response of $1/6$ bit at signal probability $1/2$. The bounds concern statistical resources, with the local ATG circuit cost and physical energy scale still open.

## Can the larger geometry supply the missing resource?

The [stationary flux study](../flux/README.md) tests the dual action on the adelic core, the remote prime algebras and the actual modular groups of incoming records. It gives a stationary source at a specified correlation cost without resetting the middle arm.

## Reproduction

Run in this directory in the repository with Python, NumPy, SciPy, ReportLab and pdfLaTeX. Leave assertions enabled. The directed arithmetic imports the [window integrator](../../../Black_Hole_Information/direction/arithmetic.py). The finite estimate uses the [previous leakage bounds](../../../Black_Hole_Information/phase-memory/energy.txt). The signed contact reads the [independent record table](../../../Black_Hole_Information/modular-current/independent.csv).

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in pulse finite capacity reuse
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error replenishment.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error replenishment.tex
~~~

| Code | Output |
| --- | --- |
| [Full pulse](pulse.py), [finite bounds](finite.py) | [Numerator sums](marks.csv) and outward intervals in the [log](checks.txt) |
| [Two orbit types](capacity.py) | [Numerical charge optimization](triangles.csv) and [comparison](capacity.pdf) for an illustrative equal mixture |
| [Shared arm and real contacts](reuse.py) | [Emission table](emission.csv) and [curves](experiments.pdf) for the explicit outer sector, including its probability |
| [Plots](figure.py) | Both figures from the computed tables |

The finite matrices test the algebraic identities. The infinite-window relaxation and asymptotic rate are proved separately in the note. The next problem is whether bounded local interactions can approach the rate on a stationary incoming stream while accounting for the origin of its fresh trace arms.
