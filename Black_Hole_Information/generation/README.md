# Can the arithmetic pulse generate the four-stage clock?

[Study](generation.pdf) · [Source](generation.tex) · [Arithmetic bounds](bounds.py) · [Finite checks](check_generation.py) · [Previous direction study](https://github.com/johnjanik/Adelic_ATG/blob/bd6e45046f5cc280596bae0d5b043c1665af5f9a/Black_Hole_Information/direction/direction.pdf#page=17)

**The original four-record preparation does not select the delayed transfer or its calibrated spectrum.** Three specified pairs of ordinary records give a conditional construction. Put one upper level in each pair. Counting the possible exchanges then gives the path with links $\sqrt3,2,\sqrt3$ and orthogonal directions supported on one and two reversed pairs.

## Which experiment?

| Records and observable algebra | Motion between endpoints |
| --- | --- |
| [Two ordinary and two reflected, pp. 3–4](generation.pdf#page=3) | The reduced density is diagonal. Even allowing hidden addresses to move, the original joint arrows conserve two positions. For reference-preserving unitaries the transfer probability from either reference endpoint is below $2.335\times10^{-5}$. |
| [Three specified pairs of ordinary records, pp. 5–9](generation.pdf#page=5) | The conditional modular flow gives $\sin^6(\beta u)$ exactly. The centered cyclic levels in units of $\beta$ are $-3,-1,1,3$. |
| [Six ordinary records with three upper levels in total, pp. 11–15](generation.pdf#page=11) | At nonzero coherence the modular logarithm has a direct link. In the weak-pulse limit success approaches $4/25$ at the paired transfer time. Almost perfect transfer requires a longer scale. |
| [Individual arm controls on the original four records, pp. 16–19](generation.pdf#page=16) | A marked sign can cancel the two shortest amplitudes. Several spectra give the same sixth-order onset in probability, the same first perfect transfer time and identical terminal matter operations. Their leading coefficients differ. |

For the accepted pair, $x=|z|^2/(ad)$ measures the opposite-arrow coherence and $\beta=\operatorname{artanh}(x)$. The real phase moment has a rigorous positive lower bound. Numerically $\beta(s)/s^2$ tends to about $2.9410\times10^{-8}$ for the original weak pulse. Near zero, the probability of retaining three specified pairs from six independent records is about $5.5481\times10^{-20}$. At exactly zero the clock stops. The transfer law describes a trial initialized at an endpoint. The modular state itself is stationary.

The [standard modular representation](generation.pdf#page=9) contains a column with the desired levels $-2,0,2,4$ in the same units. Choosing this column or fixing a phase relative to an idle sector needs further justification. Modular time has no assigned physical unit.

## What fixes the directions?

- [Sharp bandwidth and a converse, pp. 20–21](generation.pdf#page=20). For finite autonomous dynamics, delayed arrival $p_{3|0}(t)=o(t^4)$ and perfect transfer at $T$ imply $WT\ge3\pi$ on the input cyclic subspace. Equality reconstructs the path. The entire $\sin^6t$ curve also reconstructs the relative spectrum, allowing different offsets on matter sectors.
- [Symmetry and position, pp. 22–23](generation.pdf#page=22). For the original four positions and a common matter involution of nonzero trace, conjugating a calibrated generator by replica exchange changes it by at least $2\sqrt3$ in operator norm. With a scalar center, any measured directional contrast requires a direct coupling between the two marked middle words.
- [Compatibility, pp. 24–25](generation.pdf#page=24). All matchings give the same count of reversals in distribution. Two disjoint matchings give states at trace distance $\sqrt{15}/4$ halfway through transfer. Keeping the measurements for every matching generates the full twenty-word algebra.

The next test is whether arithmetic dynamics itself selects one upper level per pair and preserves that restriction before taking the logarithm.

## Reproduce

Run in a writable copy of this directory with assertions enabled. Keep the [directed Haar primitives](../direction/arithmetic.py) at their sibling path. The source archive includes this dependency.

~~~sh
python3 -B bounds.py > bounds.log
cmp bounds.log bounds.txt
OPENBLAS_NUM_THREADS=1 python3 -B check_generation.py --plot > rerun.log
cmp rerun.log checks.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode generation.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode generation.tex
~~~

The reference environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, mpmath 1.3.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. [Figures](figures.py) use Liberation Sans with a Vera fallback. The last digits of numerical checks can vary with libraries. The sample coherences in the finite checks test the matrix formulas independently of the weak-pulse estimate.

| File | Calculation |
| --- | --- |
| [bounds.txt](bounds.txt) · [obstruction.csv](obstruction.csv) | Directed interval bounds on the full first ratio-two edge, numerical phase estimate and mesh refinement |
| [checks.txt](checks.txt) | Exact tests and largest discrepancies of finite matrix identities |
| [paired.csv](paired.csv) · [cube.pdf](cube.pdf) | Exchange rate, first time, scalar calibration and the symmetric subspace |
| [matching.csv](matching.csv) | Probability of tie-free matching at finite precision after reading the valuation |
| [global.csv](global.csv) · [clocks.pdf](clocks.pdf) | Direct logarithmic link, paired and late times, success and error |
| [square.csv](square.csv) | Fourth-order probability for unit links and four phase choices |
| [marked.csv](marked.csv) · [width.pdf](width.pdf) | Distinct spectra with the same marked reversal |
| [offsets.csv](offsets.csv) | Reconstructed matter offsets, including overlapping ladders |
| [symmetry.csv](symmetry.csv) | Generator changes under exchange, including the balanced exception |
| [link.csv](link.csv) | Two contrast components and their lower bound on the required marked link |
