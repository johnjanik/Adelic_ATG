# Which cut moves a record?

[Study and proofs, 21 pages](cut-response.pdf) · [Previous two-line test](../null-writes/null-writes.pdf#page=21) · [Gravity studies](../README.md)

**The responses determine the directions of the measured position projections in the product current model.** A projection confined to one line has a uniform probability gap. The direction of the full coherent record can remain ambiguous even with every evolved position and the joint interaction fixed. Two proper modular inclusions can have very unequal signals on the original measurements.

## Two readings of the same bit

Assume the two [modular comparisons](cut-response.pdf#page=2) act on the same measured observables. Compare the original position bit $B=P_2=\mathbf{1}_{x\leq 1/2}$ with its translate by $T_j(a)$ for each axis $j$. The probability that the ideal Lüders outcomes differ is

$$
D_j(a)=\|(T_j(a)-1)B\Omega\|^2.
$$

For any nonzero displacement a zero identifies an [unused axis](cut-response.pdf#page=4) exactly. A one-time vacuum histogram cannot do this. If the projection lies entirely on one line, with interval length bounded by $\ell$, [positive energy and locality](cut-response.pdf#page=5) give

$$
D(2\ell)\ \geq\ 2p(1-p)\left(1-\frac{\log(4/3)}{\pi}\right),
\qquad p=\omega(B).
$$

| Original arm | Active direction | Inactive direction |
| --- | --- | --- |
| 1 or 3 with arithmetic state | Above 36.9% | Zero |
| 2 with trace | Above 25.6% | Zero |

With the single-line promise, 14 independent trials for each of six settings [suffice for 95% joint confidence](cut-response.pdf#page=8) in the ideal case. If a bit is mixed, [averaged responses](cut-response.pdf#page=6) determine the squared vector weights exciting only one line or both. At least one axis gives a mismatch above 6.4% at two respective widths in the product net. No comparable lower bound follows for the weaker axis.

## The unmodified matter interaction

The [interacting generator](cut-response.pdf#page=9) is $K=R_1+R_3+G$, with $R=-\log x$ and the original unit coupling. Start from $\psi\otimes\tau\otimes\psi$. Time reversal of the transition amplitudes and the density ratio along a joint arrow imply that all rational endpoints contribute with the same sign to each bit’s probability change. A pulse of duration eight increases the first two probabilities and decreases the third, each by more than $10^{-6}$. The bounds include every symmetric cutoff retaining $3/2$.

A [second experiment](cut-response.pdf#page=11) measures $B_j$, then $X_i(t)=e^{itK}B_i e^{-itK}$, then $B_j$ again. The flip probability is

$$
F_{ij}(t)=2\|[X_i(t),B_j]\Omega\|^2,\qquad
F_{ij}(8)>5.0\times10^{-6}.
$$

Every ordered pair works. If a bit is located purely on each axis, the [same evolved reader](cut-response.pdf#page=12) must act on both. Moving that reader past the respective bit on its own axis eliminates the flip in the local product model. Measuring the evolved projection this way requires a reversible pulse or equivalent direct access. This control and its implementation cost are separate from the probability bound.

## What still fails

1. A [conserved parity and a unit sign](cut-response.pdf#page=13) fix all original positions, every joint arrow, the whole interaction and all cut histories of these operators. They change one individual $3/2$ arrow from a single-line operator into a two-line operator. A comparison of [individual coherent transitions](cut-response.pdf#page=14) would see the change.
2. A [trace-preserving permutation](cut-response.pdf#page=16) puts one original position cell of mass $1/N$ on the second line. Both [half-sided inclusions](cut-response.pdf#page=17) can be reconstructed from position histories. All original position events have second-line mismatch at most $4/N$, at every displacement. The cell itself gives more than $1.81(1-1/N)/N$ at two intrinsic steps.
3. These examples vary the realization. In a [fixed observed system](cut-response.pdf#page=18) a nontrivial direction moves some generator. A retained coarse test keeps its positive signal through refinement. Measuring all finer cells and discarding their labels can change the state update.
4. In a [reciprocal field](cut-response.pdf#page=19) a nonconstant local projection can respond to both translations without either line being an independent tensor factor.

The comparison uses dimensionless cut units. Independently aligning the two actions on the probes, relating lengths to a physical metric and bounding the cost of the instruments remain open.

## Reproduction

[Calculations](checks.py) · [Expected output](checks.txt) · [PDF generator](study.py) · [Window integrals](../fronts/check_fronts.py)

| Calculation | Data |
| --- | --- |
| Finite shifts, mixed probes and sampling | [Gaps](directions.csv) · [Channels](channels.csv) · [Statistics](statistics.csv) |
| Rational enclosures of the original arithmetic experiment | [Pulse](transfer.csv) · [Flip probabilities](flips.csv) |
| Independent finite matrix model and weak directions | [Matrix checks](graph.csv) · [Weak control](weak.csv) · [Position cell](flag.csv) |

Run in this directory with the adjacent fronts directory present. The environment uses Python 3.12, NumPy, SciPy, Matplotlib, ReportLab, PyMuPDF and Linux Liberation and DejaVu fonts. The rational inequalities are tested before rounding. Finite matrix diagnostics can vary slightly with the numerical libraries.

~~~sh
set -eu
d=$(mktemp -d)
cp *.csv "$d"
OPENBLAS_NUM_THREADS=1 python3 -B checks.py > "$d/checks.txt"
for f in checks.txt *.csv
do
    cmp "$d/$f" "$f"
done
python3 -B study.py
~~~

The linked baseline is 36e3c85. The archive includes local copies of the repository manuscripts cited in the study.
