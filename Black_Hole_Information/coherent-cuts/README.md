# A coherent transition at two cuts

[Study and proofs, 24 pages](coherent-cuts.pdf) · [Earlier cut comparisons](../cut-response/cut-response.pdf#page=21) · [Gravity studies](../README.md)

**The original position and exchange histories do not force individual coherent transitions to be observable with a fixed share of each direction’s position variance.** This holds in the product current realization even with both ambient cuts supplied. A specified full-factor comparison between replicas would suffice for the doubling source. The cost of implementing that comparison remains open.

## What can stay hidden

In the original three-arm system the position bit on arm $i$ is $B_i=P_2^{(i)}=\mathbf 1_{x_i\le 1/2}$. Write $T_j(a)=e^{iaP_j}$ for either named cut translation, $X'=T_j(a)XT_j(a)^*$ and $\Omega$ for the common vacuum. The [measured disagreement and directional variance](coherent-cuts.pdf#page=2) are

$$
D_j(B,a)=\|(B-B')\Omega\|^2,\qquad
d_j(B)=\lim_{L\to\infty}\frac{1}{2L}\int_0^L D_j(B,a)\,da .
$$

- The third arm of the exchange moves by rational squares. A [squarefree arithmetic block](coherent-cuts.pdf#page=5) supports **over one eighth** of the third bit’s variance along an axis where every joint exchange step is silent. This example keeps the roles fixed.
- Now grant every single-arm power of $3/2$. In [one common experiment](coherent-cuts.pdf#page=20) all those powers on arm three are silent on an axis carrying over **2.168%** of its bit variance. For each other proposed label a [diagonal phase](coherent-cuts.pdf#page=21) preserves these observations and all joint exchanges but changes that label’s directional weight. The phase may depend on the label. For [doubling](coherent-cuts.pdf#page=4) one can change zero weight to the full source mass in an explicit placement.
- Even with the arrows supplied, their direct response on the initial state admits [no uniform relative lower bound](coherent-cuts.pdf#page=8). One placement puts more than 98.8% of the tracial bit variance along a direction receiving less than $5.5\times10^{-20}$ of every off-diagonal operator’s initial squared norm.

## A two-test inequality

For an accessible partial isometry $W$ with source $P=W^*W$, choose one of two success operations with equal probability,

$$
M_1=(W-W')/2,\qquad M_2=(W^*-W'^*)W/2 .
$$

Both are contractions. Since $P-P'=(W^*-W'^*)W+W'^*(W-W')$, the [unconditional probability](coherent-cuts.pdf#page=9) satisfies

$$
p_j(a)=\frac{\|M_1\Omega\|^2+\|M_2\Omega\|^2}{2}
\ \ge\ \frac{D_j(P,a)}{16}.
$$

The first transition in the second test can fail. Its cost in probability is included. Source projections need not commute. The [return alone](coherent-cuts.pdf#page=10) can also miss the signal.

## Which replica operation would suffice?

[Exchange a target factor](coherent-cuts.pdf#page=11) with an ordinary arm in a fresh copy with the same state. The two $\psi$ arms can each match arm one and the $\tau$ arm matches arm two. Moving only the target copy now recovers the [ordered single-arrow correlation](coherent-cuts.pdf#page=12) after division by a known partner mass. The match from arm three to arm one crosses the roles of the interaction. A classical label exchange or a permutation of entire replicas alone does not specify this comparison.

For the finite filter use [matched input and output cells](coherent-cuts.pdf#page=13) on the other ordinary arm. Use [two independent partners](coherent-cuts.pdf#page=15) so distinct outgoing and returning labels are orthogonal. The following bounds apply to every original arm on either axis, uniformly over rational cutoffs containing 2.

| Coherent operation | Cells | Lower coefficient of $D_j(B_i,a)$ |
| --- | ---: | ---: |
| Unscaled averaged interaction | 1 | $1.27\times10^{-22}$ |
| Normalized averaged interaction | 64 | $2.5\times10^{-8}$ |
| Normalized exchanged interaction | 64 | $4.2\times10^{-7}$ |

The average refers to the operator given by the fixed-algebra conditional expectation. Using this operator coherently requires more than reading the outcome of a randomized setting. The [normalized bound](coherent-cuts.pdf#page=17) assumes the corresponding contraction is available. No uniform implementation cost or relative precision at fixed pulse duration is derived. At finite resolution success includes other labels. The [limit](coherent-cuts.pdf#page=19) isolates doubling.

A fixed fraction can still be tiny if the weaker direction carries little variance. The bound applies to the stated source. The [three-quarter threshold](coherent-cuts.pdf#page=22) illustrates the danger of extending a direct pulse estimate to arbitrary position events.

**Next test** · Can the original preparation and pulse histories determine a replicated modular inclusion on the coherent operators, including the match across different roles, at controlled arithmetic cost?

## Reproduction

[Calculations](checks.py) · [Expected output](checks.txt) · [PDF generator](study.py) · [Window integrals](../fronts/check_fronts.py)

| Calculation | Data |
| --- | --- |
| Squarefree blocks and placement estimates | [Masses](frozen.csv) · [Normalized response](contrast.csv) · [Finite reflection](reflection.csv) |
| Source inequality and replica comparison | [Return alone](return_only.csv) · [16 finite experiments](experiment.csv) |
| Uniform arithmetic estimates | [Bin overlap](bins.csv) · [Coefficients and partner costs](retention.csv) · [Upper shell](ceiling.csv) |

Run from this directory with the adjacent fronts directory present. The build uses Python 3.12, NumPy, SciPy, Matplotlib, ReportLab, PyMuPDF and Linux Liberation and DejaVu fonts. Rational enclosures are checked before decimal formatting. Finite matrix diagnostics can vary slightly between numerical libraries.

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

The manuscript cites the repository at baseline f9f4cc9. The accompanying archive includes those cited studies and the window routine.
