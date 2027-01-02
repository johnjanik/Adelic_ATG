# 01.N · Stationary information in a closed adelic pulse

[Research note](valuation-flow.pdf) · [LaTeX](valuation-flow.tex) · [Checks](checks.txt) · [Previous study](../marked-transfer/README.md) · [Chiral current](../README.md)

**A closed three-arm extension of the original pulse has an entangled stationary limit on a fixed algebra of valuation measurements.** It uses the product preparation $\psi\otimes\tau\otimes\psi$ once. There are no incoming records or resets during the evolution. Every fixed compact detector eventually loses its signal, and the persistent correlations do not supply a free stream of new outputs.

## What moves and what stays fixed

The full lift replaces all three compressed translations by rational unitaries while retaining the original $\lambda_q$. A label $q$ changes the three log coordinates by $(1,1,-2)\log q$ and the three valuations at each prime $p$ by $(1,1,-2)\nu_p(q)$. The [closed walk](valuation-flow.pdf#page=3) conserves the full law of the total marked logarithm and every total prime valuation. Individual valuation variances grow quadratically in pulse time. No positive local physical energy is derived.

The [stationary limit](valuation-flow.pdf#page=6) covers local rational arrows, signs and periodic subsets of valuation levels. Local here refers to a tensor arm. The readout spans unbounded positions. A [height theorem](valuation-flow.pdf#page=5) rules out persistent capture within sublinear log height. The full lift, the use of pulse time and the readout are specified choices.

## Quantum tests

Each arm groups its valuation at three into pairs of levels. The three reports are compared and any optional local filtering is completed before selecting Pauli settings. The bounds use all rational marks.

| Experiment | Acceptance | GHZ fidelity exceeds | Mermin exceeds |
| --- | ---: | ---: | ---: |
| [Stationary limit](valuation-flow.pdf#page=9), four labels, no extra filter | 26.599% | 0.5043 | 1.423 |
| Stationary limit, four labels, filter 0.4 | 0.4754% | 0.7223 | 2.038 |
| [Fixed block](valuation-flow.pdf#page=10), strength 180, no extra filter | 19.655–20.888% | 0.6323 | 2.336 |
| Fixed block, strength 180, filter 0.5 | 0.950–1.007% | 0.8203 | 3.030 |

Fidelity above one half excludes biseparable states. The local hidden-variable bound on the Mermin combination is two. Individual local settings require coherent access to the specified arrow phases. The neutral combination is well defined without a choice of external physical time. This operator calculation does not establish spacelike separation or an experimental Bell test.

## How much can be delivered?

The [entropy bound](valuation-flow.pdf#page=14) gives at most $O((1+S)^{1/3})$ nats in distinct neutral outputs for the stated regular seeds and controls, with $S$ the total absolute marked pulse strength. A different [internal shift](valuation-flow.pdf#page=16) moves nearly pure high-prime registers into a receiver, with unbounded arithmetic access. The original pulse does not specify this shift or its orientation.

## Can a bounded-precision observer follow the pulse?

The [next study](../relational-frame/README.md) uses denominator depths to follow the motion. It recovers an entangled pair at bounded transverse precision, proves that reading the frame preserves the limiting pulse energy law and distinguishes graph energy from independent arm energies.

## Reproduction

Use Python with NumPy, SciPy and ReportLab plus pdfLaTeX. Keep assertions enabled. The scripts use the [directed window integrator](../../../Black_Hole_Information/direction/arithmetic.py). From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in spectrum witness finite_proof walk resources
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error valuation-flow.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error valuation-flow.tex
~~~

| Calculation | Result |
| --- | --- |
| [All-mark sign proof](spectrum.py) | [Numerator sums](numerators.csv) |
| [Local qubit test](witness.py) | [Weights](weights.csv) and [filter bounds](filters.csv) |
| [Finite experiment with integer convolution and rigorous tails](finite_proof.py) | [Certified intervals](certified.csv) |
| [Finite-time Fourier diagnostics](walk.py) | [Time series](finite.csv), [resolution comparison](comparison.csv), [distributions](distribution.csv) |
| [Entropy regulator and internal shift](resources.py) | [Prime registers](registers.csv) |
| [Plots](figure.py) | [Valuation steps](valuation.pdf) and [Mermin response](mermin.pdf) |

The Fourier plots are numerical diagnostics. The stationary sign and finite fixed-block bounds are proved separately. Threshold comparisons use rational arithmetic before rounding the displayed tables.
