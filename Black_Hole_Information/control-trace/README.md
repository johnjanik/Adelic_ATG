# The trace on the controls

[Study](control-trace.pdf) · [Source](control-trace.tex) · [Preceding half-turn study](../half-turn/half-turn.pdf) · [Phase couplings](echo.csv) · [Exact sign certificates](angles.csv)

**Can one arithmetic pulse supply both the control trace and a moving modular pointer while preserving coherence?** It can. In the six-record detector, successful transfer requires the trace when the auxiliaries are independent and each couples only to its own site. The existing comparison with a shared pivot permits a nontracial alternative with the very same local clock. Choosing which algebra supplies the physical clock remains open.

## The direct test on the original twenty words

Start on [pp. 16–19](control-trace.pdf#page=16). Keep the auxiliary records for reversal and compute the relative clock on the data and pointer. A matched pulsed pair with one upper site has a uniform diagonal. Its relative sign $Z$ has zero mean even when the pair is coherent. A controlled sign at each of five sites removes all off-diagonal entries from the **temporary** data marginal. Reversing the signs after the controlled pointer operation restores the auxiliaries, including any purification.

| Coupling | Intermediate control state | Pointer motion |
| --- | --- | --- |
| Five individual bits on five independent pairs | $I_{20}/20$ | Four-position arithmetic clock on each list |
| Four comparisons with the pivot on four independent pairs | $(I_{20}+x^3 C)/20$ | Exactly the same clock |
| Either coupling, with every auxiliary included in the modular calculation | Joint comparison unitarily equivalent to the original one | The obstruction on [p. 5](control-trace.pdf#page=5) returns |

Here $x$ is the single exchange coherence and $C$ exchanges each word with its complement. Every proper marginal agrees in the first two rows. On independent calibration copies the six-site test of $C$ gives expectations zero and $x^3$. The pivot phase reverses the latter. In general, under word-preserving transfer to all partners, equality of the intermediate control states for the two original phase preparations is equivalent to the trace.

## Other results

- [The pointer algebra, pp. 2–6](control-trace.pdf#page=2). The compressed neutral movements and positions generate ten four-dimensional matrix blocks, each repeated twice. The original state has equal list weights and the pulsed pointer in every block. The loss in relative entropy from restriction begins at $19x^4/4$ nats.
- [A different implementation, pp. 7–12](control-trace.pdf#page=7). Five controlled swaps write the ten list labels on five spare sites. Their reduced density is the full matrix trace on ten dimensions. Reversing the swaps erases the record. This version requires a ready register and the middle operation only sees the register and pointer. The swap lower bound concerns the stated fixed sequence of elementary gates.
- [The moving pointer, pp. 13–15](control-trace.pdf#page=13). All ten calibrated ready orbits leave one real parameter in a common six-position density. One of the original equal position ratios removes it.
- [Preserving coherence, pp. 20–22](control-trace.pdf#page=20). Keeping the quantum output allows exact reversal. Silence preserves every input, including entanglement with a reference. Discarding the outcome costs at least $3/10$ in worst-case trace distance at the specified public probabilities. The bound is attained. For a product of $n$ independent slots the optimum is $1-(7/10)^n$.
- [Testing the signs, pp. 23–24](control-trace.pdf#page=23). Among the 1,024 choices of a common real hit sign per list, only the two uniform choices attain the optimum. The next smallest error is $39/58$. The certificate file records a worst-case distribution for each orbit of signs under permutation and global reversal.
- [The matching test, pp. 25–26](control-trace.pdf#page=25). After the register write, any conditional expectation onto the full processor factor changes the joint state by trace distance at least $9/10$. The list correlation explains why a local trace can coexist with a highly correlated joint state.

## Reproduce

In a writable copy, keep [the signed shift table](../silence/shifts.csv) in its sibling directory. The following commands run from this directory with assertions enabled. Run the sign enumeration after the disturbance calculation because it reads [phases.csv](phases.csv).

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in encoder program locality identify echo loss angles
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode control-trace.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode control-trace.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. Figure labels use Liberation Sans with Vera as fallback. Floating-point tails and roundoff errors in the CSV files may vary with the numerical libraries.

| Script | Checks and data |
| --- | --- |
| [encoder.py](encoder.py) | [Log](encoder.txt), [all routes](routes.csv), 10,000 shorter schedules, eight-start gate and reset |
| [program.py](program.py) | [Log](program.txt), [orientation records](program.csv), matching projection |
| [locality.py](locality.py) | [Log](locality.txt), [entropy gap](entropy.csv), [exact series](series.csv) |
| [identify.py](identify.py) | [Log](identify.txt), [indistinguishable ready orbits](pointer.csv) |
| [echo.py](echo.py) | [Log](echo.txt), [local and shared-pivot couplings](echo.csv), complement test and purified reversal |
| [loss.py](loss.py) | [Log](loss.txt), [residual memory](residual.csv), [product slots](replicas.csv), [fidelities](phases.csv) |
| [angles.py](angles.py) | [Log](angles.txt), [convex certificates](angles.csv) |
| [figures.py](figures.py) | [Reversible write](reset.pdf), [relative entropy](gap.pdf), [disturbance](damage.pdf) |

The study treats finite arithmetic records. It does not establish a general dynamical law selecting a modular algebra or a physical horizon.
