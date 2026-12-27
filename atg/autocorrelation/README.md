# Do replicas select autocorrelation?

[Research note 43](atg-autocorrelation.pdf) · [Open the experiment locally](correlate.html) · [Source](atg-autocorrelation.tex) · [Python calculator](correlate.py) · [Finite checks](check_correlate.py)

**No.** The modular averages specify which part of an observable survives. Two different decisions on the same detector outputs can produce opposite pair coefficients. A stronger result applies when one fixed pair law must occur as the marginal of symmetric states of arbitrarily many replicas.

## The two averages

Let $w_q$ denote the marked rational arrow, $W_q=w_q\otimes w_{1/q}$ and $Y=\sum c_q w_q=Y^*$.

- Simultaneous arithmetic time keeps labels satisfying $qr=1$. On identical inputs it gives $E_0(Y\otimes Y)=\sum_q|c_q|^2 W_q$, the autocorrelation of [Note 42](../preparation/README.md).
- Relative arithmetic time keeps $q=r$. In the full window, independent prime exchanges also require equal normalized finite multipliers as in [Note 23](../selection/README.md). The surviving coefficient from two identical inputs is $c_q^2$. It can be negative.
- Imposing simultaneous stationarity and those prime exchanges on the very same arms leaves only position terms. Page 7 treats the different operation of replicating whole paired records.

Within the stationary algebra, put $C_p=W_p+W_p^*$. Both $\tfrac12 1+\delta(C_2+C_3)$ and $\tfrac12 1+\delta(C_2-C_3)$ are symmetric effects for $0<\delta\le1/8$. Their position expectations and one-arm slices agree. A marked joint test distinguishes them.

## A fixed pair density

For one frequency $q>1$, use the trace density $F_b=1+b(W_q+W_q^*)$.

| Requirement | Range of $b$ |
| --- | --- |
| Positive pair density | $[-1/2,1/2]$ |
| Also a stationary autocorrelation in the scalar marked span | $[0,1/2]$ |
| Pair marginal of symmetric states of arbitrarily large size | $[0,1/4]$ |
| Common pair marginal of symmetric densities with uniformly bounded operator norm | $\{0\}$ |

Pages 11–15 give the finite-frequency convex criterion and the exact growth rate of consistent trace densities. For one frequency the least exponential base is $1+2\sqrt b$. Page 16 gives an extendible law of rank two with position-dependent coefficients, which prevents a general single-observable conclusion.

## Three experiments

Download [correlate.html](correlate.html) and open it in a browser. It works offline.

| Tab | Try | What to look for |
| --- | --- | --- |
| Fixed pair | Compare $-1/8$, $1/8$ and $3/8$. | The first two-copy density has a negative coefficient. The second extends. The third is an autocorrelation that fails the extension test. |
| Batch decisions | Use four copies. Reverse the decision at three. | The coefficient at two remains $1/512$ while the one at three changes from $1/512$ to $-1/512$. The two analyses have the same half acceptance. |
| Clock bounds | Set the mark to three and acceptance to 50%. | The sharp limiting upper scores are about 0.346574 under the trace and 0.288675 under the arithmetic state. At two copies they are about 0.015833 and 0.021666. |

The second experiment uses the centered pair component of a bounded batch effect. The third optimizes the dimensionless score in Eq. (26) over all joint symmetric stationary effects. Each curve fixes probability in its own reference state. The score, the raw pair coefficient and the success probability are distinct quantities.

## Reading path

- Pages 2–9 compare the domains and give counterexamples with fixed marks, settings and joint measurements.
- Pages 10–16 prove the fixed-law results. A uniformly bounded consistent family of symmetric effects is scalar. A consistent family of normalized conditional densities can instead incur an exponential acceptance penalty.
- Pages 17–19 construct both signs at the $1/n$ scale and transfer the sign at three to the calibrated heat packets. The selected sign can destroy real logarithmic continuity.
- Pages 20–24 derive the limiting laws and exact two-copy spectrum for integer marks. The numerical examples use the first 127 depth intervals.
- Pages 25–26 distinguish a compatible channel on a repeated probe from a decision on a growing batch. A physical selection principle for the latter remains open.

## Reproduce the checks

From this directory use Python 3.10 or later. The calculator and tests require only the standard library.

~~~sh
python3 correlate.py pair --b=-1/8
python3 correlate.py pair --b 3/8
python3 correlate.py decision --n 4
python3 correlate.py decision
python3 correlate.py scores --q 3 --p 0.5
python3 check_correlate.py
~~~

Mark choices are 2, 3, 4 and 5. Acceptance ranges from 0 to 1. The decision calculator uses exact binomial counts for 2 through 4,096 replicas. Checks enumerate small words, count closed walks on finite paths, minimize the threshold formula and compare the ordered pairing recursion with direct geometric moments. They do not certify the general proofs, which have not been independently peer reviewed.

The vector figure is included. To rebuild it use ReportLab. The note uses pdfLaTeX with Palatino and Helvetica.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-autocorrelation.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-autocorrelation.tex
~~~
