# What survives unloading?

[Study](phase-return.pdf) · [LaTeX](phase-return.tex) · [Previous experiment](../resonant-trigger/resonant-trigger.pdf#page=23) · [The four-port register](../coherent-loading/coherent-loading.pdf#page=3) · [Matched flag](../local-flip/local-flip.pdf#page=6)

**The original independent arithmetic dynamics cannot generate the required coupling on the physical register.** A supplied interaction can preserve the accumulated phase without calculating a switching duration from the desired answer. Its admission rule still determines how much phase survives.

## An experimental test

Vary the flag energy gap $\mu$ while keeping the coupling, initial state and readout time $T$ fixed. If the dark branch stays lower and independent of $\mu$, and the only varied term is $\mu Q$ for the upper projection $Q$, a perfect return obeys

$$
\frac{d}{d\mu}\arg c(\mu)=\int_0^T P_{\mathrm{up,bright}}(t)\,dt .
$$

Here $c$ is the complex bright–dark coherence on the decoded logical register for a balanced input, normalized to one initially. [Page 5](phase-return.pdf#page=5) bounds the deviation at imperfect contrast. A fixed logical phase can pass a one-gap test and fail this derivative test.

| Question | Result |
| --- | --- |
| [Can independent pulses generate the quarter-turn?](phase-return.pdf#page=3) | Two states with identical marginals on one pair of ports must end there with probabilities zero and one. Without communication across that cut the worst trace-distance error is at least $1/2$. |
| [Can an arbitrary conserving decoder recover the delay?](phase-return.pdf#page=4) | When every accessible record ages with the flag, a fixed covariant channel into a neutral output gives a delay-independent answer. The two-delay error bound also covers approximate covariance. |
| [Can a linear coupling leave a phase?](phase-return.pdf#page=7) | A detuned exchange returns a nonzero phase. In the effective two-level dynamics a first-return quarter-turn has only 75% peak transfer. Resonant full transfer gives a half-turn. |
| [Where does the timing come from?](phase-return.pdf#page=8) | Both $(3/2)/(10/7)$ and $(7/6)/(10/9)$ have exactly the target frequency ratio $21/20$. The second pair works throughout the certified calibration interval. |
| [What replaces the programmed duration?](phase-return.pdf#page=9) | Multiply each sensor transition across a chosen cut by the controlled flag flip. Leave the free flag energy on. The phase is set by the time the mean signal spends in the admitted region. |
| [Is the quarter-turn forced?](phase-return.pdf#page=11) | A sign-only decision silent near entry and sensitive to direction admits one quadrant. At matched frequency the return phase is $i$. Other rules on the same data give a half-turn or an eighth-turn. |
| [What about one dominant signal?](phase-return.pdf#page=12) | The same decision with $3/2$ alone gives about 0.189016 radians per period. No integer number of ideal periods gives an exact quarter-turn. Choosing a close recurrence is a readout choice. |
| [Can coherence survive the switch?](phase-return.pdf#page=15) | A sharp switch can give a maximally mixed flag at crossing. Smoothing gives a uniform bound, including a reference. The rigorous counts for unrestricted arithmetic preparations are huge. |
| [How local is the exact construction?](phase-return.pdf#page=17) | On a slice with $n$ varying timing records at least $n+1$ sites per term are needed in the worst case. This leaves approximation on the prepared states open. |
| [What does a finite example show?](phase-return.pdf#page=18) | At 127 pure records per component the loaded probability is 0.999938 and the decoded sine is 0.992095. The pure example has an exact zero-gap slope of $\pi/2$ in clock units at every equal odd group size. |

The finite spin test uses pure timing states. The [large arithmetic counts](phase-return.pdf#page=14) include all inactive sensor records. The [missing-signal test](phase-return.pdf#page=16) concerns receivers that use the marked cells and treat the complement as one null outcome. The three results have different hypotheses. Neither a ready flag nor a cheap collective interaction follows from the sensor estimates.

## Reproduction

Keep [resources.py](../resonant-trigger/resources.py), [source.py](../local-flip/source.py) and [arithmetic.py](../direction/arithmetic.py) at their relative locations. Use Python with assertions enabled. The recorded run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and pdfLaTeX. Run from this directory.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in estimate check spin dwell
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode phase-return.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode phase-return.tex
~~~

- [estimate.py](estimate.py) uses rational enclosures for [amplitudes](weights.csv), [clock counts](counts.csv), [error bounds](errors.csv) and [first near returns](returns.csv). See the [recorded run](estimate.txt).
- [check.py](check.py) computes [necessary sensor counts](necessary.csv) and checks the marked pairs, ports, linear evolution and incidence norms. See [results](check.txt).
- [spin.py](spin.py) propagates permutation-symmetric pure inputs, verifies a finite physical flag block and compares [population and coherence](spin.csv) for [alternative decisions](alternatives.csv). See [results](spin.txt).
- [dwell.py](dwell.py) checks the [gap dependence](dwell.csv) by differentiating the matrix exponential and separately integrating the occupation. See [results](dwell.txt).
- [figures.py](figures.py) draws the four vector illustrations. Matrix tests and plotted samples are numerical checks. The analytic proofs are in the study.

**Next experiment** · Can a fixed sum of bounded local interactions approximate the upper-level history and the gap-dependent phase on the prepared records, with an idle test and a measurable interference signal at return?
