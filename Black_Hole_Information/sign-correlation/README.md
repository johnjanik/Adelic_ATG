# Does the preparation protect the signs?

[Research note](sign-correlation.pdf) · [Source](sign-correlation.tex) · [Previous pointer study](../pointer-algebra/pointer-algebra.pdf#page=18) · [All 441 choices](classification.csv) · [Time composition](composition.csv)

**Can arithmetic preparation intrinsically require preservation of the original auxiliary sign correlation throughout modular evolution?** In the six-record model with either original phase write, preparation alone leaves competing relative clocks. A clock can preserve the entire written calibration state and return all auxiliary entanglement exactly while changing the history of individual signs.

**A conditional positive result** follows if the family is implemented by one strongly continuous unitary group with a fixed independent environment, on every input. The environment may change. Its nearby states have nonzero overlap, which forces ordinary time composition of the induced unitary channels. In this detector that singles out the four-port clock. The two defining modular flows individually compose in time. Their relative cocycle generally needs a twist by the reference flow. Establishing physical autonomy for that relative motion remains an open step.

## A concrete check

Use five spare pairs. Give the processor the full first pair and the exchange diagonals on the other four. At $x=1/5$ the uniform correlation with the input changes from $0.2$ to $0.1942015312$ at the marked half-turn. Reading the same randomly selected exchange twice on a calibration copy gives a disagreement probability of about $1.45\%$. The proof on [pp. 8–10](sign-correlation.pdf#page=8) gives strict loss near time zero for every $0<x<1$. Neither a measurement nor a discarded outcome is needed to create the loss.

| Test | Result |
| --- | --- |
| [Original sign, pp. 4–6](sign-correlation.pdf#page=4) | Under clean reversal, the same score can be obtained by repeating an exchange reading or omitting the write on a calibration copy with the clock held fixed. The omitted-write relative entropy is exactly $r\,\operatorname{artanh}(x)(x-\mathcal C)$. |
| [One unlabelled preparation, pp. 7–11](sign-correlation.pdf#page=7) | Flip one random data phase. Equality of relative entropy before and after removing pointer coherence selects the desired clock for every auxiliary matrix subalgebra in the study. One fixed site suffices with four comparisons. Five individual pairs need access to at least five of the six possible data sites. |
| [The pivot, pp. 12–13](sign-correlation.pdf#page=12) | The pivot alone misses 66 failing five-bit groups. At $x=1/5$ any successful processor retains at most about 0.114% of the original pivot relative entropy. The full system can retain it all. |
| [Weak pulses, pp. 14–17](sign-correlation.pdf#page=14) | Initial curvature is of order $x^4$ in 408 failing choices and $x^6$ in 30. At the half-turn their disagreement probabilities have orders one and $x^2$, respectively. Rational Taylor bounds certify the limiting transitions. |
| [Individual exchanges, pp. 18–19](sign-correlation.pdf#page=18) | Perfect repetition on any faithful input throughout the motion forces clean reversal. With reversal unverified, conservation of total exchange can hide changes of individual signs. |
| [Physical time, pp. 20–23](sign-correlation.pdf#page=20) | Ordinary composition is equivalent to commutation of the two processor states. An autonomous implementation forces it. Conserving the original auxiliary modular charge with a tracial data reference would also suffice. Using the full pulsed or reference data and pointer charge would forbid the target itself. |

The processor contains all data and pointer matrices. Clean reversal means that undoing the write gives a unitary on this entire corner tensored with identity on the auxiliary space, at every time. The 441 cases count translation subgroups for the two writes. Several subgroups can produce the same motion. No probability distribution on implementations is implied.

## Reproduction

Use a writable copy of this directory alongside [blocks.py](../pointer-algebra/blocks.py) and [motion.py](../pointer-algebra/motion.py) in the sibling directory shown. The checks generate all inputs locally. Run with Python assertions enabled.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in sufficiency support record separate memory leading half composition
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode sign-correlation.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode sign-correlation.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The figures use Liberation Sans with Vera as fallback. Numerical tails can vary by platform. The smallest-index bit is on the right. The pivot is bit 0 of a six-bit word. The first stored bit is site 1. In the tables of single-generator examples, the generator column is decimal.

| Program | Checks and outputs |
| --- | --- |
| [core.py](core.py) | Common word and port coordinates, pinching, signs and scores |
| [sufficiency.py](sufficiency.py) | [Log](sufficiency.txt), [exact tests and ratio residual](classification.csv), [entropy gaps and curvature at 1/5](gaps.csv) |
| [support.py](support.py) | [Log](support.txt), [63 site sets and 56 explicit counterexamples](support.csv). A blank generator means no counterexample. |
| [record.py](record.py) | [Log](record.txt), [40 fixed-clock experiments](record.csv). Repeat columns include the factor $x$. Costs are in nats. |
| [separate.py](separate.py) | [Log](separate.txt), [individual and total exchange tests](separate.csv). Repeat columns give raw mean products. Variation is the largest Hilbert–Schmidt distance of a sector motion from sector zero. |
| [memory.py](memory.py) | [Log](memory.txt), [pivot distinguishability](pivot.csv), [16 compressed matrix tests](matrix.csv) including complex blocks |
| [leading.py](leading.py) | [Log](leading.txt), [exact small-pulse coefficients](leading.csv) by counting shortest exchanges and multiplying integer matrix series. Distance zero marks success. |
| [half.py](half.py) | [Log](half.txt), [38 orbit witnesses](witness.csv) with rational error bounds. The decimal bound rounds down the certified component. |
| [composition.py](composition.py) | [Log](composition.txt), [composition defects](composition.csv) at $x=1/5$. The first norm uses the states scaled by 80. The last compares a half-turn with two quarter-turns up to phase in Hilbert–Schmidt norm divided by $\sqrt{80}$. |
| [figures.py](figures.py) | [Three procedures](experiment.pdf), [pivot information](pivot.pdf), [leading powers](rates.pdf) |

**Next question** · Can arithmetic interactions realize the observed relative clock autonomously with a single initial time reference and controlled overlap between nearby reference states?
