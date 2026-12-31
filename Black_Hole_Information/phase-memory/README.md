# Can arithmetic build a local phase reference?

[Study](phase-memory.pdf) · [LaTeX](phase-memory.tex) · [Previous question](../local-history/local-history.pdf#page=24) · [Arithmetic window](../../atg/modular/atg-modular.pdf#page=4) · [Calibration](../coherent-loading/coherent-loading.pdf#page=20)

**The prepared records already carry a signed relative phase.** A supplied local receiver can accumulate a high-contrast qubit over a long preparation. The independent arithmetic pulse does not select the receiver, the launch or the sign of its response.

## A time-independent comparison

Write $T_z=|0\rangle\langle1|$ on the matched cell of ratio $z$, zero on unused records. The sign convention is fixed by the marked pulse $e^{isG}$. Three independent records satisfy

$$
\left\langle T_{7/5}\otimes T_{6/5}^{*}\otimes T_{7/6}^{*}\right\rangle
=i\,a_{7/5}a_{6/5}a_{7/6},\qquad
a_z=\tfrac12p_z(z-1)\sin(2s\lambda_z).
$$

The [three means](phase-memory.pdf#page=3) are positive throughout $6\le s\le3290$. Since $7/5=(6/5)(7/6)$, a common time shift cancels. Reversing all pulses reverses the sign. The magnitude is very small. At $s=140$ the [local readout](phase-memory.pdf#page=10) gives upper probabilities 0.99384 and 0.00289 for the two signs in the reduced dynamics. Reversing one contact exchanges the ideal outcomes at equal cost. The [third-order cancellation](phase-memory.pdf#page=24) explains why simply leaving the independent flips on does not generate the readout.

## How much preparation is needed?

The target is one equatorial qubit at gap $\Omega=\log(21/20)$, tested in trace distance. For a fixed nonzero pulse strength in the calibration interval the required number of independent records is of order $1/\delta$ for error $\delta\to0$. On a bounded line with finite record density the [time order](phase-memory.pdf#page=22) is also sharp. This assumes conserving operations and stationary extra resources. The construction uses a [prepared marker](phase-memory.pdf#page=11) and weak exchanges chosen for the accuracy. An [unchanged exchange](phase-memory.pdf#page=8) has low stationary contrast in the direct model.

| One percent target at $s=140$ | Necessary records for these marks | Sufficient records | Numerical active contrast |
| --- | ---: | ---: | ---: |
| Direct $21/20$ | $2.257\times10^{16}$ | $1.177\times10^{17}$ | 0.98517 |
| $7/6,10/9$ with helper reset | $4.346\times10^{12}$ | $3.372\times10^{13}$ | 0.98821 |
| $6/5,8/7$ with helper reset | $3.585\times10^{11}$ | $4.086\times10^{12}$ | 0.98988 |
| $7/6,6/5,4/3$ forward | $5.784\times10^{10}$ | $6.575\times10^{11}$ | 0.99138 |

Counts in this table are rounded. The [lower bounds](phase-memory.pdf#page=14) allow collective processing of the listed marked cells. Full access to other marks requires the [separate bound](phase-memory.pdf#page=15). On a missing input, the forward route can strand an excitation in a helper. The $4/3$ amplitude can vanish within the calibration interval. The [interval comparison](phase-memory.pdf#page=21) gives different designs whose signals stay nonzero. Their angles still require knowledge of the actual amplitudes. The benchmark strength is illustrative.

[Full pulse energy](phase-memory.pdf#page=16) means the increase in the expectation of $-\log h$ relative to the original arithmetic reference, in nats. At $s=140$ it lies between 0.00054550 and 0.00085799 per triple. The [stream costs](phase-memory.pdf#page=20) include unused positions. The [launch and memory selection](phase-memory.pdf#page=12) have additional relative entropy costs. These figures do not specify a laboratory energy or an ATG implementation price.

## Reproduction

Use the repository layout, including [resources.py](../resonant-trigger/resources.py), [source.py](../local-flip/source.py) and [arithmetic.py](../direction/arithmetic.py). The recorded environment used Python 3.12, mpmath 1.3.0, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Liberation Sans and pdfLaTeX. Run from this directory with assertions enabled. Exact comparisons assume the same numerical environment.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in energy budget stream routes universal checks
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode phase-memory.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode phase-memory.tex
~~~

| Program | Calculations | Recorded run |
| --- | --- | --- |
| [energy.py](energy.py) | [Full energy bounds](energy.csv) with rational integration, tails and the dominant-edge leakage estimate | [Output](energy.txt) |
| [budget.py](budget.py) | [Marked information](records.csv), [prices](prices.csv) and [precision](precision.csv) | [Output](budget.txt) |
| [stream.py](stream.py) | [Output states](output.csv), [progress](progress.csv), [stationary response](steady.csv) and [direct loop](loop.csv) | [Output](stream.txt) |
| [routes.py](routes.py) | [Extra marks](extra.csv), [path budgets](paths.csv), [steps](links.csv) and [missing-stream tests](tests.csv) | [Output](routes.txt) |
| [universal.py](universal.py) | [Available marks](signals.csv), [interval budgets](universal.csv), [step counts](steps.csv) and [polarity](polarity.csv) | [Output](universal.txt) |
| [checks.py](checks.py) | Joint matrix checks and [interference scan](fringe.csv) | [Output](checks.txt) |

[figures.py](figures.py) draws the five vector figures. The long streams are evaluated by powers of small reduced channels. The [checks](phase-memory.pdf#page=23) distinguish the analytical bounds from numerical examples.

**Next question** · Can arithmetic modular inclusions identify a shared degree of freedom that couples to all three marks and fixes the sign of the induced current?
