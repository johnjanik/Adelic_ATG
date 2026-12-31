# Where is a persistent record?

[Study and proofs, 18 pages](record-region.pdf) · [Return experiment](../causal-contact/causal-contact.pdf#page=8) · [Gravity studies](../README.md)

**The present modular inclusions do not force the actual writing and reading operations into the same shrinking physical regions.** They identify a shared transition. Its state-preserving reduction gives a reader belonging to the writer algebra. The full reader tests additional transitions whose placement the observed histories leave open.

## What the original return establishes

Write a sign on arm one, run the interacting modular flow for time $t$, keep only arm two, replace the other arms, run for another $t$ and read arm one. The [three clocks](record-region.pdf#page=2) are the single-record arithmetic modular action, the chosen interacting clock with unit coupling and the vacuum dilation of the continuous representation. The sign inputs and the reset are prescribed operations.

Put $b=3/2$, $w=w_b$, $P=w^*w$, $Q=ww^*$, $E=P(1-Q)$ and $T=wE$. The sign channel has Kraus operators $(3E\pm4T)/5$ and $1-E$. The original final effect is $B=1/2+(w+w^*)/4$.

- [Two labels survive](record-region.pdf#page=4). After averaging over the other inputs, the centered returned effect $Z_t(P)$ has only degrees $b$ and $1/b$ for every duration. In norm, $Z_t(P)/t^2$ tends to $k_P(B-1/2)$, with $k_P$ approximately $-6.181892\times10^{-9}$. This holds before choosing the sign on arm one.
- [The algebras overlap](record-region.pdf#page=6). The writer generates $\mathcal W=\mathrm{vN}(1,T)$. The internal modular rotations of $B$ generate $\mathcal R=\mathrm{vN}(1,w)$, which strictly contains $\mathcal W$. Already $\|[E,B]\|=1/4$. Thus the operations cannot occupy disjoint intervals on the same chiral line.
- [A canonical reduction exists](record-region.pdf#page=8). The unique arithmetic-state-preserving expectation onto $\mathcal W$ sends $B$ to $1/2+(T+T^*)/4$. This retains 80.83% of the leading return contrast. At $t=0.002$ a gain between 1.14 and 1.34 on the centered reduced effect matches both full sign probabilities exactly. The gain is the ratio of two response differences. Its selection and the realization of the reduced reader require experimental control.

## What would recover the complete reader?

Let $D_j=w^j(w^*)^j$ test for at least $j$ consecutive predecessors. The conditioned writes $T_j=w(D_j-D_{j+1})$ satisfy $T_0=T$ and $\sum_j T_j=w$ strongly. At a given stage, a von Neumann algebra contains [all these writers](record-region.pdf#page=9) exactly when it contains the full internally rotated reader.

Every finite initial list, even together with all position records, leaves the effect at operator norm distance $1/2$ from the generated algebra. Yet on the actual reset preparations, [eleven transitions](record-region.pdf#page=10) give a probability error below $3.64\times10^{-19}$ for each sign, uniformly in both leg durations. This does not assign a finite tensor height or null energy to their implementation.

## What does the geometry leave open?

1. [The history test](record-region.pdf#page=11) retains ordered products at every common dilation. Within an allowed interval embedding, a controlled parity on the later steps couples them to a sign in a separate current channel. Dilating only this channel fixes the vacuum, origin algebra and writer. All the reconstructed probe inclusions are unitarily equivalent. The [reader can nevertheless have distance one half](record-region.pdf#page=13) from any interval algebra missing the displaced sign. The affected terms carry 19.17% of the leading reply. Independent comparisons with ambient cuts away from the origin are sensitive to the relocation. The variant using the [third-arm sign](../common-origin/common-origin.pdf#page=3) instead requires a joint encoding.
2. [Shrinking a fixed history](record-region.pdf#page=14) at a positive coordinate fails because the writer has a nonzero vacuum commutator over a neighborhood of zero dilation. For new implementations in the selected current net, a [spectral estimate](record-region.pdf#page=15) gives $\ell\,\overline E_+>0.38507$ for the sign-averaged nonselective writer localized in an interval of length $\ell$. The energy is the positive generator of null translations. Its identification with physical energy remains open.
3. [A common null interval](record-region.pdf#page=16) still leaves a complementary coordinate undetermined. In a product of two current nets, an operation acting only on the first belongs to every second interval with the identity there. A sufficient test in this model is noncommutation of write and read slices separately on both lines at every stage, together with shrinking widths. The proposed test has yet to be derived for arithmetic matter.

## Reproduce the results

[Calculations](checks.py) · [Expected output](checks.txt) · [PDF generator](study.py) · [Shared window integrals](../fronts/check_fronts.py)

| Checks | Data |
| --- | --- |
| Rational enclosures, full and partial replies, local simulation | [Weights](weights.csv) · [Bounds](reply.csv) · [Gains](matched.csv) |
| Independent 216-state matrix evolution with its own weights | [Return](matrix.csv) · [Matched detector](simulation.csv) |
| State-dependent errors and worst-case distance | [Layers](layers.csv) · [Finite chains](parity.csv) |
| Lower bounds on modular spread and energy, two placements | [Scale](scale.csv) |

Run from this directory with the adjacent fronts directory present. Tested on Python 3.12 with NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8, PyMuPDF 1.26.6 and Linux Liberation and DejaVu fonts. Matrix diagnostics may vary slightly across platforms. The analytic proofs control the infinite-dimensional claims.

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

The baseline for the study links is fd3c758. The archive includes the papers cited from the repository. See also [Takesaki on conditional expectations](https://doi.org/10.1016/0022-1236(72)90004-3) and [Araki and Zsidó on half-sided inclusions](https://arxiv.org/abs/math/0412061).
