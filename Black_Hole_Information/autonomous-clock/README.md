# Can the arithmetic clock run autonomously?

[Research note](autonomous-clock.pdf) · [Source](autonomous-clock.tex) · [Previous sign study](../sign-correlation/sign-correlation.pdf#page=20) · [Arithmetic window](../../atg/modular/atg-modular.pdf#page=5) · [All subgroup comparisons](comparison.csv)

**The preparation constructs a candidate. It does not force the original relative motion to equal that candidate.** In the finite detector, the largest $c$ with $P\ge cQ$ is $1-x$. The support $\Pi$ of $P-cQ$ gives the uniform pointer lines and the positive matrix $G=cI+4(1-c)\Pi$. For every input, including superpositions of words and states entangled with a reference, the original channel of $P^{it}Q^{-it}$ is implementable by one autonomous group with a fixed independent environment precisely when

$$
P\le (1+3x)Q .
$$

Then the group is implemented by $G^{it}$. A local processor with a single fully accessible spare pair violates the bound for every $0<x<1$. At $x=1/5$ its largest relative eigenvalue is 1.68 against the bound 1.60. It still reverses the write exactly. The [finite factor theorem](autonomous-clock.pdf#page=13) gives the general commutation obstruction on the type $\mathrm{II}_1$ window with a normal independent environment. The order test uses the additional structure of this detector.

## Distinguish three realizations

| Question | Answer |
| --- | --- |
| [Does the arithmetic state supply an autonomous clock?](autonomous-clock.pdf#page=3) | The support construction gives one. Keeping the full preparation is equivalent to sufficiency of one binary experiment. For the counterexample, reverse simulation with a protected reference requires about 1.00986 binary samples per full output copy even with unconstrained channels. |
| [Can the original modular flow realize the recovered group?](autonomous-clock.pdf#page=9) | A fixed invariant matrix corner of finitely many windows exists precisely for rational $(1+3x)/(1-x)$. Two windows suffice. At $x=1/5$ eight doubling bits encode all 80 basis states, or nine with the original six data bits fixed. The logical port projections need coherent superpositions. Original diagonal positions are stationary. |
| [Can a noncommuting pair be approximated?](autonomous-clock.pdf#page=14) | On any fixed positive time interval the optimal generator width is $\Theta(\delta^{-1/2})$ for diamond distance $\delta$. A finite coherent program attains this. Rounding the spectrum preserves the exponent for the maximum height of an individual frequency ratio. |

[Fresh arithmetic records](autonomous-clock.pdf#page=20) give a different resource count. With only independent window states, tracial spectators and freely chosen joint unitary groups, the required number of fresh windows is $\Theta(\log(1/\delta))$ for a fixed noncommuting pair. The lower bound uses the window state's positive trace fraction. The upper bound concentrates a biased bit reversibly. This resource model excludes free pure auxiliary states. It permits noncovariant couplings and does not account for their synthesis. The height, width and copy-count bounds need not be attained by the same implementation.

## Reproduce the calculations

Run in a writable copy alongside the two existing sibling files [blocks.py](../pointer-algebra/blocks.py) and [motion.py](../pointer-algebra/motion.py). All calculations use locally generated inputs. Keep Python assertions enabled.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in comparison native bandwidth rounding reference operator_test
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode autonomous-clock.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode autonomous-clock.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. Figures use Liberation Sans with Vera as fallback. Numerical tails can vary with the platform. Bit strings have the lowest index on the right. Subgroup counts are not probabilities.

| Program | Checks and data |
| --- | --- |
| [common.py](common.py) | Port matrices, states and subgroup coordinates |
| [comparison.py](comparison.py) | [Log](comparison.txt), [441 subgroup choices](comparison.csv), [36 pulse cases](examples.csv). Prices are excess log ratios in bits. The restricted decision test uses only the bright subspace. The example key 32 means full auxiliary access, while 1 and 7 are decimal generators. |
| [native.py](native.py) | [Log](native.txt), [240 rational arrow pairs](arrows.csv), [three binary encodings](codes.csv). Exact integer and fraction identities. The energy label zero is bright. |
| [bandwidth.py](bandwidth.py) | [Log](bandwidth.txt), [composition speeds](speed.csv), [finite register estimates](ladder.csv). The three-level test constructs the whole simulator. The 80-dimensional calculation uses factorized overlaps. The Choi infidelity is for one input at the quarter-turn. The bounds concern the full interval. |
| [rounding.py](rounding.py) | [Log](rounding.txt), [rational frequency estimates](rounding.csv). The table counts doubling, neutral and residual coordinates and bounds the maximum single ratio height for a half-turn horizon. |
| [reference.py](reference.py) | [Log](reference.txt), [resource table](reference.csv). Rational window bounds and numerical necessary and sufficient copy counts in the freely coupled model. |
| [operator_test.py](operator_test.py) | [Log](operator_test.txt), [complex auxiliary tests](operator.csv). Ten general operator matrices from a seeded family and twelve independent checks of the joint trace estimate. The raw continuity bound can exceed two. |
| [figures.py](figures.py) | [Three routes](paths.pdf), [upper comparison](order.pdf), [register scaling](scales.pdf) |

**Next question** · Can the original matter pulse coherently load and unload the resonant four-port code with a common phase and without leaving a record of the input in the auxiliary system?
