# Can the arithmetic clock run its own cycle?

[Study](autonomous-cycle.pdf) · [LaTeX](autonomous-cycle.tex) · [Previous question](../local-flip/local-flip.pdf#page=22) · [Calibration](../coherent-loading/coherent-loading.pdf#page=20) · [Arithmetic window](../../atg/modular/atg-modular.pdf#page=5)

**A fixed interaction can do the work on a prepared sector. The original modular dynamics does not select that interaction or supply a timed start.** We retain the reachable calibration $x=1/81$, the comparison frequency $\Omega=\log(21/20)$ and the joint arrows $(r,r,r^{-2})$. One logical quarter-turn takes $T_*=\pi/(2\Omega)$. Modular evolution uses $e^{itK}$ throughout. Choosing a new generator on a finite block chooses a new driving state proportional to $e^K$.

## Three experiments

| Experiment | Result | What has to be supplied |
| --- | --- | --- |
| [Read at prescribed ticks](autonomous-cycle.pdf#page=6) | A reversible swap sets the flag lower. The controlled flip, two free steps and inverse give the quarter-turn on all 80 directions at tick six. At eight the whole process recurs. | The physical one-upper input cut, an accepted pair and a programmed generator that uses unused pointer occupations. Readout has one hole at the original port. |
| [Condition on an internal reading](autonomous-cycle.pdf#page=16) | Stationary histories are classified. Recovery of the input at zero fixes every conditional state. A conserved test selects the ready memory in half the equilibrium samples for this controller. | An encoding and a reading observable. The conserved test reduces to equal bright and upper projections during loading. It cannot distinguish opposite time directions. A stationary history need never launch a run. |
| [Leave the free gap on](autonomous-cycle.pdf#page=18) | A travelling excitation controls two swaps and two flips. Giving the memory the same gap as the flag makes both swaps conserve their combined energy. The 1,024-link final error is below **0.002868**, including an arbitrary reference. | A prepared chain and memory, an accepted flag and chosen link couplings of up to seven triples per term. The full generator has a different spectrum. The ideal auxiliary output includes the original flag's full free evolution. |

## Restrictions on the interpretation

- [Source availability](autonomous-cycle.pdf#page=4) is distinct from [preparing a start](autonomous-cycle.pdf#page=15). The explicit isolated-pair predicate has reference mass about $9.404\times10^{-7}$. With a prepared logical input it takes 737,077 independent candidates to reach a 50% chance for this predicate. Some components lack any edge with the required seven-adic valuation.
- [Perfect occupation on an open interval](autonomous-cycle.pdf#page=10) contradicts loading from a different level for a fixed physical test on finite orbits. The modular argument also applies when the input state is dominated by a finite multiple of the driving state. [A disk interpolation inequality](autonomous-cycle.pdf#page=26) precludes vanishing uniform error on a fixed interval at uniformly bounded domination.
- [A synchronized return](autonomous-cycle.pdf#page=12) of the entire initial auxiliary sector conflicts with opposite flag levels at all consecutive loaded ticks for rational density ratios and a quarter-turn. Distinct output and input clock positions evade this test.
- [The minimum relative entropy](autonomous-cycle.pdf#page=14) of an eight-reading orthogonal cyclic start at the indicated spacing is 2.0856822641 nats. Fixing the additional memory bit in this controller brings it to 2.7788294447 nats with uniform remaining inputs.
- [Spectral and strength checks](autonomous-cycle.pdf#page=24) exclude interpreting the travelling controller as a mere unitary conjugation of a finite original orbit. The pulse speed limit on page 25 assumes a shared time unit and a cap on the total off-diagonal norm.
- All errors refer to one forward sweep. The [integer certificate](autonomous-cycle.pdf#page=23) encloses the endpoint **vector norm** before any selection of the last site. The midpoint values in the figure are numerical probes of separate sectors. The [interval estimate](autonomous-cycle.pdf#page=20) is uniform away from switching boundaries and is much looser at the endpoint.

## Reproduce the study

Run from this directory. Keep the sibling files [source.py](../local-flip/source.py), [arithmetic.py](../direction/arithmetic.py) and [blocks.py](../pointer-algebra/blocks.py) in place. The checks use Python 3 with assertions, NumPy, SciPy, ReportLab, a C++17 compiler named g++ with signed 128-bit integers and pdfLaTeX with the packages listed in the source. The run used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and GCC 14.2.0. Numerical last digits and figure fonts can vary across platforms.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in ticks starts locking relational sweep matched certify stability
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode autonomous-cycle.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode autonomous-cycle.tex
~~~

| Program | Checks and outputs |
| --- | --- |
| [ticks.py](ticks.py) with [shared.py](shared.py) | All physical bijections in [labels.csv](labels.csv), both time directions, phase and reference checks, and the two continuous interpolations in [between.csv](between.csv). |
| [starts.py](starts.py) | Directed bounds on reference masses and candidate counts in [starts.txt](starts.txt). The clock costs appear in [entropy.csv](entropy.csv). |
| [locking.py](locking.py) | Integer timing congruences, the [sample family](synchrony.csv) and coupling scales. The manuscript proves the unrestricted integer statement. |
| [relational.py](relational.py) | Conditional matrix units, the stationary memory predicate in both phase conventions and [reading probabilities](stationary.csv). |
| [sweep.py](sweep.py) and [matched.py](matched.py) | Two full 272-dimensional checks, [idle memory](sweep.csv), [equal gaps](matched.csv) and [zone probabilities](profile.csv). |
| [certify.py](certify.py) and [propagate.cpp](propagate.cpp) | Rational enclosures, exact fixed-point steps with a Taylor remainder and [certified errors](certify.txt). The compiler output is temporary. |
| [stability.py](stability.py) | A three-point bound with rational constants, [sample floors](floors.csv) and a check on the cost of the growing chain. |
| [figures.py](figures.py) | The four vector figures from the supplied data. |

**Next test** · Can the original interaction produce the incoming excitation with bounded coupling and a specified start probability while preserving the reference and free flag phase on a finite time interval?
