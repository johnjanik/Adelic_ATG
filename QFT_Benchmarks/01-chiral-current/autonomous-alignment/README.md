# 01.I · Autonomous alignment of arithmetic records

[Research note](autonomous-alignment.pdf) · [LaTeX](autonomous-alignment.tex) · [Checks](checks.txt) · [Previous study](../matched-pairs/README.md) · [Chiral current](../README.md)

**A fixed open process can eliminate opposite disagreements and recover the measured entropy response. The present arithmetic dynamics leaves its direction and fresh supply undetermined.** A closed equilibrium implementation retaining the first bank cannot send any signal into the second. A coherent input gives a different conditional solution at a chosen instant.

## The experiment

At reference the two independent banks contain $N$ binary marks each with upper probability $q=2/3$. The signal changes the first probability of $X$ to $p$. A correction exchanges two bits of $Y$ where the paired words disagree in opposite directions. Keep $X$ and the number of ones in $Y$ fixed. The unavoidable number of remaining disagreements is the absolute difference of the two occupations.

The autonomous two-site model uses every eligible correcting pair at rate $\gamma/N$ and its inverse at rate $r_N\gamma/N$. These transitions have zero modular frequency. Directional rates require a preparation or environment.

| Question | Result |
| --- | --- |
| [What does stationarity forbid?](autonomous-alignment.pdf#page=3) | Preserving the complete blank product and leaving $X$ in place rules out any transmission. Preserving the two occupations permits correlations. |
| [What does the entropy require?](autonomous-alignment.pdf#page=4) | With simultaneous permutation symmetry, keeping both occupations and the first record, recovery even at one fixed nontrivial signal requires a vanishing fraction of mismatched sites. |
| [How much information?](autonomous-alignment.pdf#page=5) | At least $h_2(2/3)=0.918296$ bits of initial reservoir relative entropy per position in the limit. This quantity differs from an ATG direct-copy price. |
| [When does the two-site model recover the entropy?](autonomous-alignment.pdf#page=7) | Exactly when $r_N\to0$ and $\gamma t_N\to\infty$. A fixed positive lower bound on every microscopic reverse fraction obstructs a wider class of Markov swaps. |
| [When is every opposite pair cleared?](autonomous-alignment.pdf#page=8) | At the observation time with probability tending to one exactly when $N^{3/2}r_N\to0$ and $\gamma t_N/(\sqrt{N}\log N)\to\infty$. Positive reverse rates allow departures later. |
| [Can actual arithmetic pairs bias a collision?](autonomous-alignment.pdf#page=10) | A fresh one-upper pair from the earlier pulse calibration gives $r=40/41$. A majority of growing blocks amplifies its preference. Contact orientation, arrivals and resetting remain choices. |
| [Can a closed device work?](autonomous-alignment.pdf#page=14) | A reflection achieves exact matching on position readout with a coherent bank. A reversible cyclic comparison with ordinary inputs only matches the original record by rewriting it. |

At $p=1/2$ the target is $1/6$ bit. For $N=1024$ and $r_N=1/N$ the stationary response is 0.154441 bit but only 0.1881% of runs have cleared every opposite pair. With $r_N=1/N^2$ the corresponding values are 0.160621 bit and 97.47%. See the [comparison plot](experiments.pdf).

The distinction between the reference modular energy and the pulsed preparation is essential. The one-upper sector is energy-degenerate in the original reference. The two exchange signs have different weights after the pulse. Using that changed state to define the auxiliary modular generator would split their energies. The calculation concerns measured binary records. It gives no autonomous physical clock calibration or geometric area law.

## Where does the bias come from?

The [next study](../replenishment/README.md) follows one shared trace arm through successive pulses. It derives the emitted neutral signal, proves convergence of the arm to equilibrium and computes the supply rate with collective control.

## Reproduction

Use Python with NumPy, SciPy and ReportLab, plus pdfLaTeX. Keep [the previous alignment table](../matched-pairs/alignment.csv) in its sibling folder. From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in dynamics timing resources controls
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error autonomous-alignment.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error autonomous-alignment.tex
~~~

| Code | Outputs |
| --- | --- |
| [Autonomous generator and equilibrium](dynamics.py) | [Time evolution](transient.csv), [stationary limits](limits.csv). A zero exponent in the second table denotes the directed process $r=0$. |
| [First-passage and critical profile](timing.py) | [Finite times and limiting integral](timing.csv) |
| [Information and arithmetic supplies](resources.py) | [Memory](memory.csv), [majority contacts](contacts.csv), [active coherence](coherence.csv) |
| [Other autonomous controls](controls.py) | [Spectator-dependent rates](spectators.csv), [coherent reflection](reflection.csv), cyclic comparison in [checks](checks.txt) |
| [Figures](figure.py) | [Completion](experiments.pdf), [information](information.pdf) |
