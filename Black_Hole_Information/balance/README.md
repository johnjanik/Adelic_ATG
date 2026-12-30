# Must energy-balancing records forget the timing alternative?

[Study](balance.pdf) · [Source](balance.tex) · [Checks](check_balance.py) · [Previous timing study](https://github.com/johnjanik/Adelic_ATG/blob/08ce54fff47e367aa53e97da8081be85b1b00bd5/Black_Hole_Information/timing/timing.pdf#page=26)

**Reversibility and modular energy conservation permit a perfect record.** Both middle working positions have the same energy. The two balancing words also have equal energy. A controlled exchange can therefore store the distinction without moving the working positions. The inverse restores the full quantum state, including correlations with a reference.

## Three experiments

1. [Start from the same middle inputs](balance.pdf#page=4). Both alternatives initially have balancing word 01. One gate exchanges the balancing words for both alternatives. A second gate exchanges them for just one. Both preserve every joint statistic of the working positions and matter. The second leaves a perfectly readable bit. Both cost exactly $\log_2 5$ shared amplitude bits in the specified finite tensor model.
2. [Run one autonomous path per encoding](balance.pdf#page=7). From a common endpoint, halfway through, the two middle positions each occur with probability $3/8$. Conditional on those positions the balancing pair contains zero or one bit depending on the path. The endpoint trip removes that record by the final time. A separate writer can leave a persistent record of an initial middle input. Both paths give the same two-probe statistic at every time on the original independent pulsed triples.
3. [Demand the coherent output on the working pair](balance.pdf#page=6). With the same initial environment, preservation of the basis positions and the equal superposition forces every complementary output to agree on the alternatives. For label rotations the [calibrated pulse test](balance.pdf#page=21) must resolve a signal of order $s^2$. Decoding with access to the balancing records is a different experiment.

## Arithmetic price of a full transfer

The [proof on pages 10–14](balance.pdf#page=10) uses four clock triples as separate sites and the matter assembly as a fifth site. All remainders and rejected inputs are included. The rates apply to the specified reversible transfer at time $\pi/2$. Initial preparation, implementation of the marks, physical switching and a clock rate are outside this price.

| Rejected inputs | Common compensation | Separate compensation |
| --- | ---: | ---: |
| Fixed pointwise | $3$ | $\log_2 9$ |
| Same phase of $-1$ on 1010 | $\log_2 9$ | $\log_2 9$ |

The phase is measurable on coherent rejected inputs. This comparison shows why the idle action matters. A minimum-price rule with a fixed idle action would favor sharing in the four-word family. The present dynamics does not require such minimization.

## Information below the working labels

For the common word the balancing records themselves are identical. The [unused working addresses](balance.pdf#page=15) on the full first ratio-two edge still distinguish the alternatives at order $s^2$. A two-vertex arithmetic set removes that dependence exactly with a reduction in activation. [Finite filters](balance.pdf#page=19) retain at least that reference mass and give trace distance below $107/m^2$ for denominator cutoff $m$, uniformly in pulse strength. These results concern the arithmetic coordinates after identifying each upper endpoint with its lower address. They exclude an external purification of the initial mixed records.

## Reproduce

Use a writable copy with Python assertions enabled. From this directory run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check_balance.py --plot > rerun.txt
cmp checks.txt rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode balance.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode balance.tex
~~~

The reference environment used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The [figure script](figures.py) uses Liberation Sans or Vera as a fallback. It generates the [clock diagram](exchange.pdf) and the [visibility bound](visibility.pdf). Last floating-point digits can depend on the platform.

| File | Meaning |
| --- | --- |
| [prices.csv](prices.csv) | All four assignments with identity completion or either single unused middle sign. Each two-site column reports its exact rank against the other three sites. The center column gives the binary word used in the interpolation proof. |
| [paths.csv](paths.csv) | Activation, unnormalized exchange and field probability in the numerical example on page 22, for sign $+1$ and polarization $1/4$. The middle probability in its own column uses an endpoint input. |
| [tradeoff.csv](tradeoff.csv) | Pure balancing rotations and their visibility, trace distance, guessing probability and working-state error. |
| [arithmetic.csv](arithmetic.csv) | Haar masses, pulse couplings, log odds coefficient, address lower bound and reference activations. |
| [addresses.csv](addresses.csv) | Conditional probabilities restricted to the two arithmetic subsets on page 16. The distance here is for that restriction. |
| [cutoff.csv](cutoff.csv) | Number of candidate rational moves, the analytic estimate and a tighter sum through denominator 1024 with a bounded tail. These are upper bounds, independent of pulse strength. |
| [checks.txt](checks.txt) | Exact rank checks, numerical discrepancies and small-strength tests. |

The test activation on page 22 uses large binary weights to check the circuit identities. The arithmetic activation probabilities are computed separately on page 18.
