# Can one pointer amplify circulation?

[Manuscript, 19 pages](amplification.pdf) · [LaTeX](amplification.tex) · [Earlier finite measurement](../finite-delay/finite-delay.pdf#page=6) · [Research index](../README.md)

**Yes for the shared arithmetic cost of the controller.** Use the [earlier local low cut and high tag](amplification.pdf#page=4) coherently. A persistent meter identifies the common pulse sign with probability above 99.35% for every strength $998\le s\le1002$ and known delay $0<t\le1/2$. For equally likely signs the final reading carries over 0.94 bits. The proof includes all additional positions on every tagged orbit. It uses a deterministic interval bound, independent of the statistical location of the calibration crossing.

**The fresh record cost per bit diverges at short delay.** Any receiver restricted to position controls and one forward clock per record gets at most $0.806Nt$ bits about a fair sign from $N$ triples. The construction attains the order $N=\Theta(1/t)$ for constant success. For immediately measured, independent binary tags the necessary order is at least $1/t^2$. That comparison concerns the specified classical readout. Other quantum measurements can have different access to the state.

## What the meter does

1. Supply a fresh three-arm arithmetic record with the same unknown pulse strength and sign throughout. Keep the prepared clock available. Cycle through 16 choices of four local signs. Copy the third-arm bit $[x_3\le1/8]$ into a blank local bit and ignore it to reject the [reversed orientation](amplification.pdf#page=5). A 32-setting schedule using only signs gives the same filtered average.
2. Give one two-level meter opposite rotations controlled by the first arm, one before and one after a positive modular delay. Discard the triple and retain the meter. When the clock is frozen the rotations cancel. With the clock running the mean phase is linear in $x=t\sin\theta$ to leading order and the loss is at most quadratic. The initial response equals the negative of the earlier tagged slope with the local first cut. The finite-delay observables differ.
3. Choose the [rational angle and count](amplification.pdf#page=12) from the delay alone. Read the sign of Pauli $X$ once. All records contribute, including those outside the rare tag. No inverse clock, successful-tag conditioning or pulse oracle is needed.

For an observer limited to operations **between whole 16-record cycles** at a quarter-turn kick, the [optimal short-delay limit](amplification.pdf#page=17) for uniform 99% success satisfies $1.2042\times10^{13}<\lim_{t\downarrow0}tN_{99}(t)<1.2068\times10^{13}$.

## What is being charged?

Keep the arithmetic labels open at the two contacts per record. The intermediate meter is connected throughout. The shared price is the asymptotic ATG comparison rate on many independent copies of **that entire controller** at fixed $N$. This counts a separate meter site, with unit price for a shared binary equality label. Independent repetitions use fresh hidden signs when computing bits per experiment.

| Resource | Result |
| --- | --- |
| [Rational controller](amplification.pdf#page=13) | Exactly one shared amplitude bit, below 1.064 per detected bit. Retaining both density indices doubles the rate. |
| [Dyadic implementation](amplification.pdf#page=14) | At most 37 shared amplitude bits. Repeated contacts are exact permutations and only the two boundaries require rounding. |
| [Separately priced gates](amplification.pdf#page=18) | Two shared amplitude bits per triple. If all replicas of arm one and the meter share a site, the added gates are local. |
| [Preparations](amplification.pdf#page=16) | At $t=1/2$ the sufficient rational schedule uses about $4.71\times10^{23}$ triples. Each pulse contributes more than $2\times10^{-6}$ nats of modular relative entropy. |
| [Memory noise](amplification.pdf#page=18) | An additional coherence multiplier $\eta$ per triple multiplies the signal by $\eta^N$. |

The controller price assumes coherent memory, fresh inputs, label access and the continuing clock. It gives no bound on online communication, input preparation or duration. The construction uses the tagged current. A deterministic sign for all pooled high outcomes remains open.

## Reproduce

Work from this directory in the repository layout. Python 3.12 with assertions enabled suffices for the bounds. The first program regenerates the [561 grid intervals](edge.csv). The second consumes them. Both use rational estimates and outward rounding.

~~~sh
set -eu
d=$(mktemp -d)
cp edge.csv "$d/reference.csv"
python3 -B edge.py > "$d/edge.log"
cmp "$d/edge.log" edge.txt
cmp "$d/reference.csv" edge.csv
python3 -B budget.py > "$d/budget.log"
cmp "$d/budget.log" budget.txt
~~~

- [Arithmetic calculation](edge.py) and [log](edge.txt) give both signs, the mean outside coupling and the all-input visibility bound.
- [Budget calculation](budget.py) and [log](budget.txt) cover the long product, the short-delay constant, information, preparation and classical comparison.
- [Independent tests](checks.py) and [log](checks.txt) check direct partial traces, both filters, the earlier derivative, matrix exponentials at the entire grid, exact rational restrictions and small cyclic meters. The long sequence is bounded analytically.

For the independent numerical tests and document build the reference versions are NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Liberation Sans and pdfLaTeX.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
python3 -B checks.py > "$d/checks.log"
cmp "$d/checks.log" checks.txt
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -output-directory="$d" amplification.tex
pdflatex -no-shell-escape -halt-on-error -output-directory="$d" amplification.tex
~~~

[Vector figures](figures.py) show the [meter](pointer.pdf), [four-position rates](signal.pdf) and [phase accumulation](contrast.pdf). The programs reuse [certificate.py](../finite-delay/certificate.py), [circulation.py](../modular-current/circulation.py), [energy.py](../phase-memory/energy.py), [resources.py](../resonant-trigger/resources.py), [source.py](../local-flip/source.py) and [arithmetic.py](../direction/arithmetic.py). See [ATG comparison](../../atg/comparison/atg-comparison.pdf#page=2) and [BHI–10](../resources/bhi-10.pdf#page=3) for the shared-label convention.
