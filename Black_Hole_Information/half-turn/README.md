# The arithmetic modular half-turn

[Study](half-turn.pdf) · [Source](half-turn.tex) · [Earlier symmetry calculation](../transfer-gap/transfer-gap.pdf) · [Clock comparison](cocycles.csv) · [Coherent probes](probes.csv)

**Can arithmetic preparation select equal amplitudes and align the hit phases?** A conditional construction does both. Keeping all the data coherences in the joint clock forbids that same readout. The present ATG comparison allows both the successful construction and other rational interactions.

## The conditional result

The three opposite partners and the ready port form a four-position space. The pulse conditional on one upper position gives $[(1-x)I+xJ]/4$, where $J$ is the all-ones matrix. Opposite arrows cancel the complex phase in each exchange. The relative modular gap against the trace is $\Omega=\log((1+3x)/(1-x))$.

- [One start, pp. 2–4](half-turn.pdf#page=2) gives return amplitude $(3+\exp(i\Omega t))/4$ and the same hit amplitude $(\exp(i\Omega t)-1)/4$ on every compatible word.
- [All eight starts, pp. 5–6](half-turn.pdf#page=5) must describe one unitary with the existing real signed shifts. The only nontrivial time modulo the period is $t_*=\pi/\Omega$. The result is $(I-K)/2$ with $q=1/4$. The single four-position reflection and the assembled order-six gate are distinct operations.
- [The residual, p. 6](half-turn.pdf#page=6) is the signed cubic defect $-71x^3/4+O(x^4)$ when one outcome is discarded. Conditioning on silence preserves the entire state. A separate complex phase correction or a device that changes with the starting position permits other angles.

## Which clock can implement this?

Compare the joint pulsed state against the same data state with the pointer tracial. Use the corner retaining precisely the ready port and valid partners for each word. Include every fixed-word pointer algebra. Among these algebras the largest one permitting a word-preserving readout with every valid hit nonzero retains exactly the ten complementary pairs of data words.

| Test | Result |
| --- | --- |
| [Restriction before taking the modular powers](half-turn.pdf#page=8) | The data factors cancel when each block has a common partner list. Putting the trace on the data in both states also gives the desired clock on the full algebra. |
| [The full joint algebra](half-turn.pdf#page=9) | A conserved positive form forces a common output pointer on all coherently connected words. Only the ready port belongs to every list. This obstruction already holds on the initialized pointer. |
| [Reading the list physically](half-turn.pdf#page=11) | The retained fraction of the original phase relative entropy is asymptotic to $x^4/3$. A controlled operator in the restricted algebra can instead be used directly on coherent inputs. |
| [Two original phase probes](half-turn.pdf#page=12) | One probe follows the four-position clock. The other has positive minimum error. Even allowing arbitrary target phases, the larger error in pure-state trace distance is bounded below by a quantity tending to 0.206049386 in the weak-pulse limit. |
| [Arithmetic comparison](half-turn.pdf#page=16) | An invertible local tensor map relates the full rational gates with $q=1/4$ and $1/49$. Zero denominator growth in time selects equal amplitudes but is stronger than the permitted linear growth. |
| [Phase comparison](half-turn.pdf#page=18) | On the active cut grouping all data against the pointer, aligned edge signs give rank five. All other normalized two-record signs give six. Both ranks become six when the identity on rejected words is included. |

The open issue is whether the preparation requires the trace on the controls and the arithmetic state on the moving pointer while preserving data coherence, without imposing that assignment externally.

## Reproduce

Use a writable copy with the [original shift table](../silence/shifts.csv) at the sibling path. The study archive includes this input and the previous [pulse](../generation/generation.pdf), [detector](../silence/silence.pdf) and [transfer](../transfer-gap/transfer-gap.pdf) notes. Run in this directory with assertions enabled.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in ports corner metric probes price
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode half-turn.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode half-turn.tex
~~~

Reference environment used Python 3.12, NumPy 2.3.5, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. Floating-point tails can vary by library. Plots use Liberation Sans with Vera as fallback.

| Script | Checks and data |
| --- | --- |
| [ports.py](ports.py) | [Exact projections](ports.txt), [column intersections](supports.csv), [assembly defect](turn.csv) |
| [corner.py](corner.py) | [Log](corner.txt), [190 word pairs](pairs.csv), [72 cocycles](cocycles.csv), [entropy](entropy.csv) |
| [metric.py](metric.py) | [Log](metric.txt), [two-word bounds](metric.csv) |
| [probes.py](probes.py) | [Exact plane identities](probes.txt), [numerical floors and rates](probes.csv) |
| [price.py](price.py) | [Log](price.txt), [sign ranks](ranks.csv), [power denominators](height.csv) |
| [figures.py](figures.py) | [Partner lists](masks.pdf), [modular turn](assembly.pdf), [distance bounds](floors.pdf) |

The classification is analytic. The finite data check the formulas and illustrate their size. No simulation of a spacetime or a gravitational interaction is assumed.
