# Can the arithmetic pulse reveal which way the clock moved?

[Study](direction.pdf) · [Interactive experiment](direction.html) · [Source](direction.tex) · [Haar bounds](arithmetic.py) · [Dynamical checks](check_direction.py) · [Prior transfer study](https://github.com/johnjanik/Adelic_ATG/blob/480ecb7f7be14279788d9edb8887ee2548a2c352/Black_Hole_Information/rejection/rejection.pdf#page=22)

**The preparation distinguishes the endpoints. It does not force a separate starting record or a nonzero contrast in the marked middle positions.** There is a positive result for the directions determined by the interaction. A delayed endpoint arrival forces two orthogonal initial transitions. The calibrated spectrum makes those transitions reconstruct the complete four-stage clock. They can be coherent combinations of the marked words.

## Try the experiment

Download [the self-contained HTML](direction.html) and open it locally. Choose the original reversal, the seven-label clock or a complex rotation. Change the observation time and compare the probability of reaching 01 from each endpoint. The first-motion curve follows the subspace selected by the initial transition out of 00. The mean square uses the full modular period. The script loads no external resources.

| Interaction | Contrast in 01 at the earlier maximum for the reversal | Signed product divided by $r^2$ | Mean square of the marked contrast |
| --- | ---: | ---: | ---: |
| Original reversal | $1/(2\sqrt3)$ | $21/256$ | $9/256$ |
| Seven-label clock | $0$ | $0$ | $0$ |
| Complex rotation | $1/\sqrt{24}$ | $0$ | $45/1024$ |

The signed product measures the endpoint difference in one copy and the middle difference in a second copy at the same modular time. The complex example shows why the signed product alone is incomplete.

## What the calculations establish

- [Preparation, pp. 3–8](direction.pdf#page=3). On the full first ratio-two edge, conditional on the separately compensated clock, the difference $r(s)$ of starting probabilities for 00 and 11 has a certified positive coefficient between $3.1907$ and $3.1915$ times $10^{-6}$ at order $s^2$. It stays positive for $0<|s|\le 1$. A sufficient clock algebra contains both endpoint projections. Separate local output channels preserving two settings also retain the individual bits. A joint observation can merge the middle words.
- [Dynamics, pp. 9–12](direction.pdf#page=9). The seven-label interaction preserves the same matter history and passes the same regional modular test as the reversal. At a fixed read time, changing the pulse recovers the contrast by a second derivative or three-setting interpolation. This needs stable dynamics across pulse settings.
- [Stationary comparison, pp. 13–16](direction.pdf#page=13). Use the diagonal relative modular action on two equally prepared cells and tracial matter. Two nonzero pulse settings recover the entire mean squared contrast for any finite autonomous exact endpoint exchange. It is positive if and only if some time has nonzero contrast. Under separate balancing, literal idle rejection and the rational five-site convention, positivity certifies a price of at least $\log_2 9$ per transfer.
- [Reconstruction, pp. 17–20](direction.pdf#page=17). Exact exchange and $p_{3|0}(t)=o(t^4)$ force orthogonal first transitions out of the endpoints. With the calibrated spectrum and transfer time they determine the path up to a unitary identification. A lossless observation of the state orbit must retain those projections. Delay, spectral calibration and retention of the orbit are explicit hypotheses.
- [Operational costs, pp. 21–24](direction.pdf#page=21). A smaller arithmetic example matches hidden addresses. The full edge has very low activation. The note computes the sample cost of two estimators and the best possible final endpoint classification after a sharp middle read without an independently stored starting label.

## Reproduce

Run in a writable copy with assertions enabled.

~~~sh
python3 -B arithmetic.py > bounds.log
cmp bounds.log arithmetic.txt
OPENBLAS_NUM_THREADS=1 python3 -B check_direction.py --plot > rerun.log
cmp rerun.log checks.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode direction.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode direction.tex
~~~

The reference environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The arithmetic script uses only the standard library and directed integer bounds. Numerical matrix checks can differ in their final digits. [Figure code](figures.py) uses Liberation Sans or the bundled Vera fallback to draw the [synchronized signals](paired.pdf) and [measurement loss](disturbance.pdf).

| File | Contents |
| --- | --- |
| [arithmetic.txt](arithmetic.txt) | Weighted generator bound, volume and mass intervals, four quadratic coefficients and the endpoint bias |
| [cutoffs.csv](cutoffs.csv) | Rational numerator cutoffs, one coefficient tail bound and outward enclosures for the second-order bias |
| [pulse.csv](pulse.csv) | Enclosures of $r(s)/s^2$ and activation over whole strength ranges starting at zero, using the limit at zero |
| [checks.txt](checks.txt) | Exact moment tests and maximum discrepancies for the matrix calculations |
| [directions.csv](directions.csv) | Directional components for real rotations, trace projection loss, synchronized scores and post-measurement error |
| [histories.csv](histories.csv) | Four position probabilities and three signed scores at enlarged test bias 0.31 |
| [recovery.csv](recovery.csv) | Five independent generators with the same endpoint exchange, the two-setting estimator at biases 0.20 and 0.57, and direct time averages |
| [calibrated.csv](calibrated.csv) | Real, complex and matter-mixing examples for the reconstruction theorem and the two directional components |
| [measurement.csv](measurement.csv) | Endpoint transfer probability after a pointer coupling, for three overlaps and four times |

The enlarged test biases check the polynomial identities. Physical pulse probabilities in this arithmetic model are computed separately in the first three tables. The coefficients on the full arithmetic edge use no finite subset selection.
