# Can arithmetic locality select three neutral pairs?

[Study](pairing.pdf) · [Source](pairing.tex) · [Prior clock construction](https://github.com/johnjanik/Adelic_ATG/blob/51d88b9f8f46abc280f4253ff9708cccbbe291ec/Black_Hole_Information/generation/generation.pdf#page=7) · [Two-record tests](monitor.py) · [Modular checks](check_pairing.py)

**The result depends on which regions the arithmetic comparison supplies.** With three named sites and two replicas, a strictly local neutral filter accepting both endpoints has to select one excitation at each site. Six identical records with a single reference flow admit several choices. There is a symmetric measurement that works without a preferred pairing, but the original state does not require that measurement.

## What is forced before taking a logarithm?

| Setting | Implication |
| --- | --- |
| [Two copies of three specified sites, pp. 3–4](pairing.pdf#page=3) | The two-copy locality equations give a unique position filter. The chosen sector is the largest central block of the three pair algebras. |
| [Each active two-record region admits a pulsed-state-preserving conditional expectation, pp. 5–7](pairing.pdf#page=5) | Overlapping exchanges are impossible. Of 32,768 graphs, six satisfy this criterion and connect the specified complementary endpoints. Larger complete regions also give compatible inclusions when those are the ones tested. |
| [Full stationary state, p. 8](pairing.pdf#page=8) | For every nonzero coherence no proper position event is invariant. In the weak-pulse limit the global motion leaves a specified cube with probability $34/75$ at the paired transfer time. |
| [Three multiplicatively independent marks used twice each, pp. 22–23](pairing.pdf#page=22) | A single reference clock separates the three counts. The tested marks give different exchange rates. |

## A symmetric measurement

On the twenty words of weight three, each word admits six of the fifteen matchings. Write $P_\pi$ for the eight-word projection of matching $\pi$. The instrument sends $R$ to the direct sum of $P_\pi R P_\pi/6$. It has no rejection on this input sector. The [two-record monitoring construction](pairing.pdf#page=10) monitors unequal pairs without disclosing their orientation. It requires access to the competing pairs, storage of the assignment and coordination between stages.

Taking the modular logarithm with the assignment still present gives a conditional reversal probability $\sin^6(\beta u)$, with $\beta=\operatorname{artanh}x$ for opposite-arrow coherence $x$. At transfer every superposition of a word and its complement survives, including entanglement with a reference. [Forgetting the label first](pairing.pdf#page=19) produces a direct endpoint link. Searching by repeated sharp tests preserves the matching probabilities but attenuates intermediate coherences by $7/13$.

[Conditional uniqueness, pp. 14–17](pairing.pdf#page=14), uses a covariant word-preserving measurement with access only to equality of levels. Requiring the three logical factors in each branch to admit state-preserving expectations then fixes the entire update. The original marked positions also permit orientation-dependent operations. [Full statistical recovery, p. 18](pairing.pdf#page=18), would exclude every such symmetric matching instrument, with entropy loss at least $3x^2+O(x^3)$ nats for weak coherence.

[The coherent implementation, p. 21](pairing.pdf#page=21), costs $\log_2 20$ shared amplitude bits in the seven-site dyadic comparison for the accepted tensor and $\log_2 21$ with an orthogonal rejection output. Those prices concern rational representatives up to common scale. The modular parameter has no assigned physical unit.

## Reproduce

Run in a writable copy with assertions enabled. Keep the [Haar primitives](../direction/arithmetic.py) at the sibling path. They are included in the study archive.

~~~sh
python3 -B incidence.py > incidence.log
cmp incidence.log incidence.txt
python3 -B monitor.py > monitor.log
cmp monitor.log monitor.txt
python3 -B arithmetic_checks.py > arithmetic.log
cmp arithmetic.log arithmetic.txt
OPENBLAS_NUM_THREADS=1 python3 -B check_pairing.py --plot > run.log
cmp run.log checks.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode pairing.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode pairing.tex
~~~

The reference run used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. [Vector figures](figures.py) use Liberation Sans with Vera as fallback. Last digits of numerical checks may vary with libraries.

| Script | Outputs |
| --- | --- |
| [incidence.py](incidence.py) | [Exact checks](incidence.txt), [component sizes](graphs.csv), [common matchings](incidence.csv), [sharp search coefficients](paths.csv) |
| [monitor.py](monitor.py) | [Filter enumeration](monitor.txt) and [finite weak measurement bounds](weak.csv) |
| [arithmetic_checks.py](arithmetic_checks.py) | [Rational cut ranks](arithmetic.txt) and [enclosures for the marked rates](marks.csv) |
| [check_pairing.py](check_pairing.py) | [Symbolic and matrix checks](checks.txt), [disturbance and entropy](sectors.csv), [direct links and transfer](alternatives.csv), [all distance layers](motion.csv) |
| [figures.py](figures.py) | [The six matching choices](matchings.pdf) and [four different clocks](alternatives.pdf) |
