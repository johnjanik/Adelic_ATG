# Does circulation survive the full orbit sum?

[Manuscript, 25 pages](orbit-sum.pdf) · [LaTeX](orbit-sum.tex) · [Earlier question](../modular-current/modular-current.pdf#page=26) · [Research index](../README.md)

**Near a positive calibration, the full sum on the three marked edges appears to reverse. The sum on all complete copies of the original loop stays positive there.** Both estimates include larger overlapping orbits. A third observation uses the original density alone and needs no arrow labels.

## What enters the sum

Use the original state on arms one and three and trace on arm two. Order the positions by the original density. Form the pulse and modular logarithm on the [whole list](orbit-sum.pdf#page=4) before evaluating any edge. Let $I_z$ count each rising occurrence of ratio $z$ once, in the original state. The orientation uses positive vector evolution and the original order $c=6/5$, $v=7/6$, $y=7/5=cv$.

At $s=1000$, in billionths per unit modular time, the estimates are

| Observation | Three positions | Four or more positions | Total |
| --- | ---: | ---: | ---: |
| $I_c+I_v-I_y$ | +6.167 | −10.194 | **−4.027** |
| Every embedded loop $1\to m\to y\to1$ with $m=c$ or $v$ | +1.652 | −0.052 | **+1.600** |

The first row includes an edge even when no such loop closes. The second counts a shared edge once for each complete path. No test here excludes other positions. [All rising pairs together](orbit-sum.pdf#page=19) give an estimated −21.644 with standard error 0.083 at that strength.

## What is proved

- [Absolute convergence and stationarity](orbit-sum.pdf#page=5) give exact cancellation for log dilation and every prime valuation when all ratios enter. No potential has a net transport in the undisturbed state.
- [The marked cubic coefficient](orbit-sum.pdf#page=7) exceeds $6.8559\times10^{-15}$. The marked sum starts positive at weak positive strength. [Recurrence](orbit-sum.pdf#page=9) rules out a common strict sign at all positive doubling calibrations for both dressings together.
- [A five-position orbit](orbit-sum.pdf#page=10) contains the original three edges and reverses their signed sum throughout $[998,1002]$. This has positive state mass. A pointwise counterexample alone cannot determine an integrated sign.
- [Two position thresholds](orbit-sum.pdf#page=20) recover the entire family of edge sums in principle. Perform an unread binary measurement of $\log h\ge\alpha$, keep the prepared clock and read the upper tail above $\alpha+\delta$. Integrating its initial slope over $\alpha$ gives

$$
B_s(\delta)=\sum_{z>1}\min(\delta,\log z) I_z(s).
$$

The right derivative at zero is the sum on every rising edge. The drop in derivative at $\log z$ recovers $I_z$. A [single fixed pair](orbit-sum.pdf#page=23), measuring $h\ge1$ and then reading $h\ge3/2$, has a strictly positive weak cubic response on the full state.

## What relies on sampling

The [design](validation.md) was fixed after a [pilot](pilot/currents.csv) and before a fresh 202-million-address run. Under ideal independent sampling, the simultaneous error budget is below 0.001. It covers the [doubling crossing](orbit-sum.pdf#page=14) inside $(998,1002)$ for either address sign and the [marked and loop signs](orbit-sum.pdf#page=18) throughout the interval. The crossing need not be unique. This model bound does not cover pseudorandomness or floating-point errors.

All-rising and [threshold scan](orbit-sum.pdf#page=22) results are exploratory. A separate 202-million-address sample for the fixed pair estimates −1.709 with standard error 0.025 at 1000 in the same units. This is a measurement response. No physical time orientation, automatic detector, finite implementation price or energy flux is inferred.

## Reproduce the study

Run from this directory with assertions enabled. The reference build used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, GCC 14.2 with C++17, ReportLab 4.4.9, Liberation Sans and pdfLaTeX. Numerical logs can differ in their last digits across systems. The default commands below regenerate both reported samples. The earlier pilot is retained for comparison.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
python3 -B cubic.py > "$d/cubic.log"
cmp "$d/cubic.log" cubic.txt
python3 -B witness.py > "$d/witness.log"
cmp "$d/witness.log" witness.txt
python3 -B sample.py "$d"
python3 -B integrate.py "$d" > "$d/integration.log"
python3 -B calibrate.py "$d" > "$d/calibration.log"
python3 -B envelope.py > "$d/envelope.log"
python3 -B checks.py "$d" > "$d/checks.log"
python3 -B thresholds.py "$d" > "$d/thresholds.log"
python3 -B fixed.py "$d" > "$d/fixed.log"
for study in integration calibration envelope checks thresholds fixed
do
    cmp "$d/$study.log" "$study.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error orbit-sum.tex
pdflatex -no-shell-escape -halt-on-error orbit-sum.tex
~~~

For a short check use the two interval programs and [envelope.py](envelope.py) with the saved [moments](moments.csv). To generate the graphs alone run [figures.py](figures.py).

| Calculation | Evidence |
| --- | --- |
| [Cubic terms](cubic.py) and [reversed orbits](witness.py) | [Rational tails](cubic.csv) · [Witness intervals](witness.csv) |
| [Sampling plan](sample.py), [Haar digits](orbit.cpp), [couplings](couplings.cpp) and [full matrices](integrate.py) | [Estimates and standard errors](currents.csv) · [Log](integration.txt) |
| [Calibration](calibrate.py) and [current bounds](envelope.py) | [Doubling entries](calibration.csv) · [Grid](sampling.csv) · [Uniform intervals](uniform.csv) · [Tail charges](envelope.txt) |
| [Independent checks](checks.py) | [103 intersections](intersections.csv) · [Matrix and prediction checks](checks.txt) |
| [Position scan](thresholds.py) and [fixed cuts](fixed.py) | [Gaps](gap.csv) · [Scan summaries](thresholds.csv) · [Four fixed-cut groups](fixed.csv) · [Weak bound](fixed.txt) |

Earlier code is imported from [circulation.py](../modular-current/circulation.py), [energy.py](../phase-memory/energy.py), [resources.py](../resonant-trigger/resources.py), [source.py](../local-flip/source.py) and [arithmetic.py](../direction/arithmetic.py). Keep the directory layout when reproducing the calculation.
