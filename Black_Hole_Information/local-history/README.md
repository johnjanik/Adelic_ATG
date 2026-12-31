# Can a local interaction reproduce the history?

[Study](local-history.pdf) · [LaTeX](local-history.tex) · [Previous question](../phase-return/phase-return.pdf#page=20) · [Arithmetic inputs](../phase-return/phase-return.pdf#page=6) · [The physical sites](../local-flip/local-flip.pdf#page=10)

**No, for vanishing error at the original single flag in one fixed beat period.** The tests use the prepared states. They do not demand a good approximation on arbitrary sensor inputs. The early obstruction to a purely local receiver is visible in one interior read. The timing and gap tests apply even if many weak interactions reach the same flag.

Let $\Omega=\log(21/20)$ and $T=2\pi/\Omega$. The active bright target has upper probability one on $(T/4,T/2)$ and zero elsewhere. It remains lower on dark inputs or when either sensor bank is idle. The coherent return is $D+e^{i\mu T/4}\Pi$ with common records. The gap probe varies only $\mu$ on this flag, keeping everything else fixed. At calibration $\mu=\Omega$.

| Test | Result | Main hypothesis |
| --- | --- | --- |
| [One record at each frequency](local-history.pdf#page=16) | Only one lower configuration can load. Pulsing the higher frequency reduces its probability. | Total energy conserved, null blocks preserved, no other energy source |
| [One interior read](local-history.pdf#page=4) | Reliable discrimination requires influence from an increasing number of records. Bounded-degree graphs and uniformly small interaction tails fail at fixed time. | Independent copies with bounded relative entropy, bounded term size and strength per site |
| [Occupation over time](local-history.pdf#page=8) | The mean absolute error has a positive lower bound. Even ignoring fixed switching regions can fail under [bounded autonomous dynamics](local-history.pdf#page=9). | Uniform bound on the total transition strength at one flag. The stronger test also bounds local free energies |
| [Reversed contact](local-history.pdf#page=10) | A partner can give the same amplitude at every real gap and the reversed history at clean return. | Real prepared basis and product diagonal free reference |
| [Gap interval](local-history.pdf#page=14) | Unit visibility in the limit throughout an open interval forces vanishing dwell, even when no target phase is given. | Bounded transition strength, fixed input and gap-independent dark comparison within each sweep |
| [Single calibrated gap](local-history.pdf#page=15) | A purely flag-changing resonant contact returns a real amplitude. A quarter-turn requires at least $\pi/2$ in action from the part preserving the flag level. | Static resonant interaction relative to the common free evolution |

### What the phase alone misses

The [four-level exchange](local-history.pdf#page=18) reaches the resonant action bound in the effective model. The negative sign gives $i$ and the correct phase slope $T/4$, yet the maximum upper probability is $1/2$. The other sign gives $-i$ at the same cost. Each microscopic term involves at most 13 triples. Many such terms still connect the register directly to a growing number of inputs.

A [finite harmonic construction](local-history.pdf#page=21) approximates both the history and the prescribed return. It writes the two edges into its coefficients. Its site count per term and its strength budget grow as the target error is reduced. Neither example derives a choice of interaction from the arithmetic pulse.

### Reproduce the study

Use the directory layout in this repository. The required earlier Python sources are [estimate.py](../phase-return/estimate.py), [resources.py](../resonant-trigger/resources.py), [source.py](../local-flip/source.py) and [arithmetic.py](../direction/arithmetic.py). The recorded run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Liberation Sans and pdfLaTeX. Run with assertions enabled in this directory. Exact text comparisons assume the same numerical environment.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in reach gap pair four kernel
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode local-history.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode local-history.tex
~~~

- [reach.py](reach.py) gives directed arithmetic bounds for [record counts](reach.csv), [neighborhoods](balls.csv) and [occupation error](speed.csv). [Output](reach.txt)
- [gap.py](gap.py) checks the reversed trajectories, derivatives and complex-gap estimate. [Interval bounds](band.csv) · [Output](gap.txt)
- [pair.py](pair.py) tests the two actual marked inputs including their null blocks. [Eligible masses](pair.csv) · [Output](pair.txt)
- [four.py](four.py) checks resonant phase costs and the four-level solution. [Time samples](history.csv) · [Gap sweep](detuning.csv) · [Sufficient counts](samples.csv) · [Output](four.txt)
- [kernel.py](kernel.py) integrates the prescribed drive and bounds the required resources. [Errors](smooth.csv) · [Trajectories](curves.csv) · [Output](kernel.txt)
- [figures.py](figures.py) draws the five vector figures from the tables. The analytic results and the scope of the numerical checks are in the [study](local-history.pdf#page=23).

**Next test** · Can a fixed local network accumulate a phase reference over a longer preparation time, with a measured rate, a finite transition width and an independently justified direction?
