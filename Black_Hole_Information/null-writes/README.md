# Writing on two null lines

[Study and proofs, 21 pages](null-writes.pdf) · [Earlier localization criterion](../record-region/record-region.pdf#page=16) · [Gravity studies](../README.md)

**The same arithmetic exchange supplies a noncommuting pair on each side of every division of three whole records into two nonempty groups.** Inferring complementary null coordinates from those groups remains open. The same experiment can live on a single line. Even embeddings that involve both lines need not give a uniform second commutator.

## One operational test for all three records

Use the [original return](null-writes.pdf#page=2). Write a sign on arm one, run the exchange, retain only arm two, reload the other two arms, run the exchange again and read arm one. The coupling is one as in the previous study. Define $\Delta$ as the plus probability minus the minus probability. The probe is a separate modular rotation $\exp(iuR)$ with $R=-\log x$ at one or more stages.

| Rotation | Location in the experiment | Phase weight |
| --- | --- | --- |
| $u_1$ | After writing on arm one | $-1$ |
| $u_2$ | On the surviving middle record | $+1$ |
| $u_3$ | At the first preparation of arm three | $+2$ |
| $v_3$ | At the second preparation of arm three | $-2$ |

[Every contributing exchange path](null-writes.pdf#page=9) gives the same phase. With $\omega=\log(3/2)$ the exact response is

$$
\Phi=\omega(-u_1+u_2+2u_3-2v_3),\qquad
\Delta(\mathbf u)=\operatorname{Re}(e^{i\Phi} Z_P).
$$

The half-difference upon reversing all rotations is $-\operatorname{Im}Z_P\sin\Phi$. For equal internal durations $0<t\leq1$ the coefficient exceeds $3.6\times10^{-10}t^3$. A unit shift in any row alone gives an absolute half-difference above $1.4\times10^{-10}t^3$. Equal shifts in the first two rows cancel exactly, as do equal shifts in the last two rows. The ordinary unshifted return has magnitude above $8.6\times10^{-10}t^2$.

- The derivative detects noncommutation of the state density and effective reader at each tested stage, placing the sign difference in the appropriate one. The shifts require independent access. The exchange does not schedule these probes.
- Two-valued phases on the original source projections also work. The [middle projection](null-writes.pdf#page=7) has a different amplitude with a lower bound of $3.0\times10^{-10}t^3$. Keeping eleven transitions in the final reader changes the odd contrast by less than $7.28\times10^{-19}$ uniformly in the rotations.
- The bounds hold as the interaction cutoff increases through symmetric sets containing $3/2$, with preparations fixed, and for the infinite exchange. A [conservative sample calculation](null-writes.pdf#page=8) illustrates why this does not settle laboratory feasibility or ATG implementation cost.

## Two tests at the same cut

[Transport the earlier writer and later reader](null-writes.pdf#page=3) to the middle from opposite sides, before applying the irreversible replacement. Take expectations over omitted records and evaluate $m_J=i\sigma_J([X_J,Y_J])$ on the retained group. These are separate state tests of the operator histories. In particular a test on arm three alone uses a coherent calibration on arm two. The operational phase test above keeps the original inputs.

| Whole arms on a line | Lower bound on absolute commutator mean at unit durations |
| --- | --- |
| 1, 12 or 13 | $0.009$ |
| 2 | $7.5\times10^{-11}$ |
| 3 | $4.2\times10^{-11}$ |
| 23 | $3.0\times10^{-9}$ |

The [bounds](null-writes.pdf#page=6) control every rational path by the product of its labels. In a [product current net](null-writes.pdf#page=10), if each group occupies its own line and the histories have localized interval representatives, disjoint projected intervals would make the corresponding pair commute. Shrinking widths would force coincident limiting coordinates at that cut. This conditional inference does not locate the equipment throughout the experiment.

A [vacuum-preserving interchange](null-writes.pdf#page=11) changes the line assignment while preserving all common boost histories. In a [different family](null-writes.pdf#page=12), both lines participate while the second-line commutator norm for every pair of unit slices is at most $8\theta$. The internal statistics stay fixed as $\theta$ goes to zero. [Positive translation energy](null-writes.pdf#page=13) limits the signal if the physical intervals also shrink.

## A different realization with two translations on one field

Use the [reciprocal construction](../paired-cuts/paired-cuts.pdf#page=3) with one-particle momenta $p$ and $\kappa/p$. The two edge algebras at a common corner have [scalar intersection](null-writes.pdf#page=14). With fixed finite channel count the mean commutator [vanishes uniformly](null-writes.pdf#page=17) over both unit balls for each fixed normal state as the product of widths tends to zero. The one-channel vacuum bound is $O(\kappa ac)$ for widths $a,c$.

For any deterministic local writer in the plus interval acting on vacuum and a normalized opposite Weyl reader, fixed positive contrast requires mean plus energy of order at least $1/[a(\kappa ac)^2]$. An [explicit coherent pulse](null-writes.pdf#page=19) achieves this order with contrast tending to $e^{-1/2}$. The exponent for equal widths is five. This example concerns a particular field and reader. Identifying the pulse with the arithmetic matter interaction or its energy with a physical Hamiltonian would require further work.

## Reproduce the results

[Checks](checks.py) · [Expected output](checks.txt) · [PDF generator](study.py) · [Window integrals](../fronts/check_fronts.py)

| Calculation | Data |
| --- | --- |
| Rational enclosures at finite and infinite cutoff | [Convolution sums](convolution.csv) · [Operator slices](slices.csv) · [Probability bounds](return.csv) |
| Independent 216-state diagnostic with different weights | [Histories and reset](graph.csv) · [Local clocks](clock.csv) |
| Geometric comparisons and statistical precision | [Two controls](tags.csv) · [Reciprocal field](reciprocal.csv) · [Trial counts](precision.csv) |

Run from this directory with the adjacent fronts directory present. Tested on Python 3.12 with NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, ReportLab 4.4.9, PyMuPDF 1.26.6 and Linux Liberation and DejaVu fonts. Matrix and quadrature diagnostics may vary slightly across platforms. Exact rational inequalities are checked before converting table entries to decimals.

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

Study links use baseline 6d23ecb. The archive contains local copies of the cited repository papers. The kernel derivation uses the NIST Digital Library of Mathematical Functions [integral](https://dlmf.nist.gov/10.32#E10) and [series](https://dlmf.nist.gov/10.31#E2).
