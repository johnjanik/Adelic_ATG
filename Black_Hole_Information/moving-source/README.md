# Can an excitation carry its own start record?

[Study](moving-source.pdf) · [LaTeX](moving-source.tex) · [Previous question](../autonomous-cycle/autonomous-cycle.pdf#page=27) · [Continuous contact](../continuous/continuous.pdf#page=4) · [Velocity sectors](../sectors/sectors.pdf#page=3)

**In the chosen chiral current model the original exchange emits a readable initialization signal at every nonzero coupling.** Its probability contrast survives at every flight distance. An interaction acting on independent arithmetic triples alone cannot signal between those triples. A spatial translation and the free vacuum at a definite time are inputs to the positive result.

## The experiment

Run the same contact continuously in two trials. The early trial has already run for time $d$ when the late trial begins. For a suitable bounded local effect moving with an occupied speed, the difference between its early and late probabilities is exactly constant and positive. All trials count. An assertion only about positive counts in the early trial would miss the vacuum background.

| Test | What the calculation establishes |
| --- | --- |
| [What does the original resonant pair do?](moving-source.pdf#page=4) | For the reachable calibration with $6<s<3290$, free modular evolution of the pulsed pair transfers a supplied lower flag with probability below 0.001061 at every time. |
| [Can arbitrarily large rational moves occur?](moving-source.pdf#page=5) | The product of the largest square divisor root on the third arm and the common divisor of the first two finite arms is conserved. The weight of orbits allowing height at least $H$ is $H^{-2+o(1)}$. Constant unconditional success costs growing preparation entropy. |
| [Can the exponent be attained?](moving-source.pdf#page=7) | A family of two-prime labels has mass of order $H^{-2}/\log^2 H$. A common calibration gives over 96.77% conditional transfer. Its pulse strength grows as $H^4$. Rational height and distance travelled on the current are distinct. |
| [Does a constant interaction emit a signal?](moving-source.pdf#page=10) | Use the full local contact and a positive right-moving translation. An argument from cyclicity, separation and the relative unitary proves emission at each occupied speed. Resolving individual speed components in the multiple-speed model is an extra capability. |
| [Is the same exchange a receiver?](moving-source.pdf#page=13) | For common translation and delay equal to the interval length, an effect linear in the translated exchange has nonzero response outside a discrete set of couplings. The all-coupling theorem allows a more general local field effect. |
| [Which arithmetic ratio matters?](moving-source.pdf#page=14) | Over 96.63% of the initial interaction variance comes from $3/2$. The $21/20$ term contributes less than $5\times10^{-10}$ of that variance. Neither fraction is an arrival probability. |
| [What can one detection certify?](moving-source.pdf#page=15) | Translation energy and half-line relative entropy are bounded independently of flight distance. At unit strength, length one and delay two the optimal single-trial success for equal priors is below 0.500715. At least 1,580,866 independent preparations would be necessary for 99% success. |
| [Where is the time recorded?](moving-source.pdf#page=19) | The right boundary beyond which every test still agrees with vacuum is $a+vd$ on speed $v$ for a contact with edge $a$. Locating that boundary is an ensemble experiment. Changing only the spatial size of the contact can make all contrasts arbitrarily small. |

The bounds concern the supplied current realization and arithmetic reference measures. They do not establish a bound on the tensor-map price of manufacturing a localized interaction or a speed-selective receiver. The launch energy comes from preparing the free vacuum with a different Hamiltonian governing the subsequent evolution. A state stationary under the full Hamiltonian would show no change with age.

## Reproduction

Run from this directory with assertions enabled. The imported conservation checker uses NumPy. The figures use ReportLab. Keep the sibling files [arithmetic.py](../direction/arithmetic.py), [source.py](../local-flip/source.py) and [check_conserved.py](../conserved/check_conserved.py) in place. The PDF requires pdfLaTeX and the packages in the preamble. Python 3.12, NumPy 2.3.5 and ReportLab 4.4.9 were used for the recorded run.

~~~sh
set -e
for f in rates bands contrast
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode moving-source.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode moving-source.tex
~~~

- [rates.py](rates.py) integrates the trace and state weights with directed rational enclosures, bounds all tails and checks the isolated flag. See [recorded results](rates.txt), [selected terms](weights.csv) and [costs](costs.csv).
- [bands.py](bands.py) proves the uniform numerical inequality by interval bounds, cross-checks individual couplings and enumerates [sample prime pairs](bands.csv). The displayed sample masses, entropies and transfer minima are floating-point illustrations. The analytic prime-counting argument is in the manuscript. See [recorded results](bands.txt).
- [contrast.py](contrast.py) reads the upper variance from the first calculation, checks the adjacent integer trial thresholds and bounds the effect of shrinking support. See [recorded results](contrast.txt), [trial counts](trials.csv) and [width bounds](shrinking.csv).
- [figures.py](figures.py) draws the launch diagram and the two numerical figures. Fonts may vary with the system.

**Next test** · Can a reversible local receiver use the strong $3/2$ component of the exchange to trigger the $21/20$ flip with a controlled rate of missed and unwanted loads, including the effect on a reference-entangled input?
