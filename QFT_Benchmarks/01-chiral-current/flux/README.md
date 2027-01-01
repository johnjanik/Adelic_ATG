# 01.K · Stationary information flux and arithmetic time

[Research note](flux.pdf) · [LaTeX](flux.tex) · [Checks](checks.txt) · [Previous study](../replenishment/README.md) · [Chiral current](../README.md)

**The existing modular dynamics does not require a renewable information supply or select a corrective sign.** A particular use of the dual scale action reproduces the trace distribution on positions. The original doubling frequency prevents that position experiment from directly supplying a full trace arm. A stationary correlated stream can sustain the same neutral receiver indefinitely, with a calculable input cost and either sign.

## Where a current could enter

| Test | Result |
| --- | --- |
| [Stationary budget](flux.pdf#page=2) | The relative entropy rate of incoming records bounds what fresh output ports can receive. Correlations must be included even when every one-record state is equilibrium. |
| [Tomita–Takesaki time](flux.pdf#page=3) | The fixed position algebra and recurrent rational phases obstruct transport of commuting fresh noncommutative ports. Every normal state-preserving endomorphism of the single arithmetic arm is onto. |
| [Dual scale motion](flux.pdf#page=5) | The measured window has unit crossing intensity per unit log scale. Unit-density independent replicas and nearest-neighbor timing give the exact trace law on accepted positions in the limit. Other densities or sampling rules give different laws. |
| [Quantum test](flux.pdf#page=8) | Exact trace masses at doubling require at least half the target weight outside the original frequency. Compensating arrows change the energy account. |
| [High primes](flux.pdf#page=9) | For prime threshold $P$ and maximum generator height $\log B$, the limiting fraction of the original divergence available is $1-1/\alpha$ when $\log B/\log P\to\alpha\ge1$. It is the same depth information. |
| [Actual local clocks](flux.pdf#page=10) | Invariance of commuting record factors under the actual joint modular group forces product states. For split finite factors a forward inclusion suffices. A separate bound uses only a finite modular-time interval for a fixed receiver. |

## A supplied stationary source

The [construction](flux.pdf#page=13) uses a diagonal density $1+\delta F f(X_1)f(X_2)$ relative to the product of two equilibrium outer records and a fair flag record. The centered function $f$ compares two levels at $6/5$. All proper marginals stay at product equilibrium. Independent cells arrive in sequence at one shared middle arm. Two copies of the original interaction act together, followed by the same flag-controlled exchange each time.

At $s=1000$ and $\delta=\pm1/2$ the good probability changes by $\pm1.460503\times10^{-9}$ on fair active data. The incoming cost is $1.350579\times10^{-8}$ nats per encounter in both cases. The middle marginal remains exactly at equilibrium, and the [time-average proof](flux.pdf#page=16) allows correlations with the past.

The incoming state is stationary under the prescribed reference clock. Its own modular action changes local arrow phases. That difference explains how the construction avoids the product-state theorem. The supply, the encounters and the sign-sensitive contact are assumptions of the example. This calculation does not derive a physical clock or gravitational power.

## What could generate this input?

The [next study](../three-record/README.md) tests overlapping modular inclusions, derives a signed response from the doubling arrow and constructs a stationary source with an explicit spin budget. Reversing the source polarization reverses the current.

## Reproduction

Use Python with NumPy, SciPy and ReportLab, plus pdfLaTeX. Keep assertions enabled. The pulse calculation uses [the previous study](../replenishment/pulse.py) and its [rational window integrator](../../../Black_Hole_Information/direction/arithmetic.py). From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in crossings stream clocks
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error flux.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error flux.tex
~~~

| Source | Output |
| --- | --- |
| [Log spacings](crossings.py) | [Density dependence](density.csv), [finite replicas](gaps.csv), [comparison plot](spacing.pdf) |
| [Pulse, clock debit and comparator](stream.py) | [Stationary signal](signal.csv), [direction plot](directions.pdf) |
| [Modular and prime tests](clocks.py) | [Finite upper estimates](tail.csv), [checks](checks.txt) |
| [Figures](figure.py) | Both plots from the tables |

The tables use floating-point evaluation except for the reported rational intervals at doubling. The finite checks test identities used in the proofs. They do not estimate mixing times or the cost of synthesizing the collective operations.
