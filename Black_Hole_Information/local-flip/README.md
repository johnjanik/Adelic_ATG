# Can local interactions generate the 21/20 flip?

[Study](local-flip.pdf) · [LaTeX](local-flip.tex) · [Previous loading question](../coherent-loading/coherent-loading.pdf#page=27) · [Pulse](../generation/generation.pdf#page=2) · [Arithmetic window](../../atg/modular/atg-modular.pdf#page=5)

**The controlled flip has a local implementation on an identifiable arithmetic source.** The original independent preparation does not guarantee that source or select the interaction. A single arithmetic prime supplies a reversible sign in a successful construction and also obstructs a deterministic start from any finite unrestricted supply.

## What the calculation establishes

We retain the [previous calibration](../coherent-loading/coherent-loading.pdf#page=20) at $x=1/81$, so $q=21/20$ and $\theta=t\log q$. Each site is one three-arm arithmetic record. Locality counts the triples in a Hamiltonian term before compression. We assume the original joint dilations, address positions and specified inter-record controls. No spatial metric or physical switching mechanism is derived.

| Test | Finding |
| --- | --- |
| [Is the phase still observable?](local-flip.pdf#page=3) | The joint quadratures on the pointer and flag read $\cos\theta,\sin\theta$ throughout the wait. With an exact forward quarter-turn the bare pointer has zero visibility. For initial upper probability $w$, the quarter-turn channel error is $w$ and pointer visibility is at most $2\sqrt{w(1-w)}$. |
| [Where is the full pulse already a flip?](local-flip.pdf#page=5) | The position expectation of $G^2$ identifies the isolated pairs on the first lower source. A concrete subset has mass above $4.5873\times10^{-7}$, more than 9.0486% of that source. A three-level component elsewhere prevents a single raw pulse from succeeding on the entire source. |
| [How is it controlled?](local-flip.pdf#page=9) | On this subset two forward pulses, a relative pivot phase and a sign using divisibility by seven make the pivot contact. Neutral rotations control it on the bright line. The same full operation is its inverse on both flag levels. |
| [How local can the interaction be?](local-flip.pdf#page=10) | Four-site terms suffice for a static symmetric generator. Three cannot do so in the fixed-address, word-preserving model with full list invariance, symmetric partners, no extra working levels and a prescribed action on both flag levels. A switched three-site sum suffices. |
| [Can pair interactions suffice?](local-flip.pdf#page=13) | Strict invariance of the permitted lists forbids pointer motion. With temporary leakage amplitude at most $\eta$, the optimal integrated operator norm grows as $\Theta(1/\eta)$ for an exact endpoint in the finite marked model. This cost is distinct from the height of implementing a sign. |
| [Can the full first source be used?](local-flip.pdf#page=16) | A finite sign average and product formula approximate the operation uniformly over inputs and wait times. The sufficient counts are large. The real-position predicates are idealized controls. |
| [What prevents unrestricted starts?](local-flip.pdf#page=18) | Some records cannot change the valuation at seven. With the twelve original matched reference addresses and $n$ unrestricted reference triples, the worst-time half diamond error of an echo that is exact at zero is at least $b_7^{12}a_7^n$, where $b_7>0.95664473377$ and $a_7>0.95945180466$. This uses the free modular wait and fixed controls. It gives no numerical lower bound on a bounded time horizon. |
| [Does reversibility select the contact?](local-flip.pdf#page=22) | Switching the controlled sector gives the opposite time direction with identical position probabilities on basis inputs, the same support size and a clean inverse. A quarter-turn distinguishes the channels perfectly. |

## Reproduce the calculations

Run in this directory with the sibling files [arithmetic.py](../direction/arithmetic.py), [register.py](../coherent-loading/register.py) and [blocks.py](../pointer-algebra/blocks.py) in place. All inputs are generated locally. Keep Python assertions enabled.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in source inert locality pairwise coherence filter
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode local-flip.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode local-flip.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The figures use Liberation Sans with Vera as fallback. Last digits of floating-point checks can vary. The lowest site index is the rightmost binary digit. The support and locality arguments are analytic. Sampled matrices serve as independent checks.

| Program | Evidence |
| --- | --- |
| [source.py](source.py) | [Directed mass, pulse strength and finite-prime exceptions](source.txt). The set of rational candidates on the specified rectangle reduces to the two listed vertices after applying the real inequalities. |
| [inert.py](inert.py) | [Haar probability intervals](inert.txt) and [uniform error bounds](inert.csv). The independent columns count missing primes among fresh triples alone. The pooled columns also include the twelve original triples. The last two columns are lower bounds on error. |
| [locality.py](locality.py) | [Log](locality.txt) and [60 contact comparisons](locality.csv). Four-site static sums, switched three-site sums and the full inverse. |
| [pairwise.py](pairwise.py) | [Log](pairwise.txt) and [action and leakage table](pairwise.csv). Character changes are implemented explicitly by pairs of signs. The count covers one load including both mixer directions. |
| [coherence.py](coherence.py) | [Log](coherence.txt), [joint quadratures](coherence.csv) and [visibility envelope](visibility.csv). Includes a three-address, five-dimensional reference test across all 80 inputs and a reversed clock. |
| [filter.py](filter.py) | [Log](filter.txt), [three-level pulse simulation](chain.csv) and [uniform resource ceilings](filter.csv). The last table uses analytic bounds rather than executing the long schedules. |
| [figures.py](figures.py) | [Branches](branches.pdf), [visibility](trade.pdf), [two sources](paths.pdf) and [recurrence bound](prime.pdf). |

**Next question** · Can the original arithmetic dynamics supply a local controller for the source test, loading pulse, free wait and inverse, with an explicit unconditional start probability and no externally chosen phase schedule?
