# Must arithmetic preparation preserve the timing sectors?

[Read the study](timing.pdf) · [Source](timing.tex) · [Run the checks](check_timing.py) · [Previous study](https://github.com/johnjanik/Adelic_ATG/blob/f47e68cf115d8e1aa2274eaf7f7f13e20d3ef0da/Black_Hole_Information/inherited/inherited.pdf#page=23)

**The original isolated clock can lose the distinction.** Its transitions move a relative real position conserved by every calibrated pulse. An [explicit conditional expectation](timing.pdf#page=3) keeps the full state at every pulse strength, the joint arrows, the positions and the reference modular action. Applied independently on each record it lowers the optimal equal-prior discrimination probability for the two sector states from $1$ to $5/6$. This is an algebraic counterexample. It does not price every position cutoff or fix the individual arm arrows.

## A clock drawn from the same pulses

[Four independent triples](timing.pdf#page=8) can carry the two timing bits and balance their modular weights. The decisive question is whether the balancing records reveal **which** bit is excited.

| Working positions | Balancing record for 00 | For 01 | For 10 | For 11 | Observable coherence |
| --- | --- | --- | --- | --- | --- |
| Shared compensation | 11 | 01 | 01 | 00 | Positive at order $s^2$ on the calibrated edges |
| Individual compensation | 11 | 10 | 01 | 00 | Zero at every pulse strength |

These choices have identical activation and ordered position probabilities. For the first, a position-fixing channel preserving the full stationary preparation for pulse strengths accumulating at zero must retain the middle exchange. The [smallest sufficient clock algebra](timing.pdf#page=10) is $\mathbb C\oplus M_2\oplus\mathbb C$. This supplies the missing link in the [conditional phase argument](timing.pdf#page=26). The original field product [cannot see the coherence](timing.pdf#page=23). A separate [dyadic rotation and position readout](timing.pdf#page=24) can.

## Precision matters

For strength $s=H/\sqrt n$ with $H>0$ fixed, compare the original stationary state with its output under a channel fixing the full position algebra pointwise. Use a fixed edge of positive mass. Sector recovery below refers to the first encoding with the reference distribution of unreported addresses.

* [Disjoint reported clocks](timing.pdf#page=15) can lose all their exchange coherence with vanishing joint trace distance on the reported preparation.
* On the full stationary input, [one sum over all pairs](timing.pdf#page=16) shows that vanishing error protects the average exchange. Permutation equivariance extends the conclusion to each designated pair. Other records may control the channel.
* [Without permutation equivariance](timing.pdf#page=21), $o(n^{-1/2})$ error protects every designated pair. An $O(n^{-1/2})$ error can hide complete dephasing of a named record. The threshold concerns order in $n$ and gives no uniform guarantee on arbitrarily rare addresses.

The preparation by itself leaves the encoding, the comparison accuracy and the physical cost of the collective detector open.

## Reproduce

From a writable copy of this directory with Python assertions enabled, run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check_timing.py --plot > rerun.txt
cmp checks.txt rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode timing.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode timing.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. Floating-point discrepancies can vary across platforms. The plot uses Liberation Sans with Vera as fallback. Run `python3 -B figures.py` separately to regenerate the [stationary bound](collective.pdf).

| Data | Interpretation |
| --- | --- |
| [arithmetic.csv](arithmetic.csv) | Reference mass of the first lower endpoint, phase moment, coupling, activation, conditional contrast and entropy coefficients from arithmetic shell sums. The last column is $b_q^2$ in (17). Shell cutoffs 48 and 64 agree to the displayed precision. |
| [encodings.csv](encodings.csv) | Four compensations, with middle positions listed in binary. The protected algebra has complex dimension six or four. |
| [collective.csv](collective.csv) | Direct matrix moments and trace distances for 2–8 records. Each slot retains a factor $\ell$ on its off-diagonal entries. The exchange retains $m=\ell^2$. The finite bound uses both second moments. |
| [scaling.csv](scaling.csv) | Formula evaluations through $2^{24}$ records. The collective bound uses twice the input second moment to bound the sum of both second moments. |
| [named.csv](named.csv) | Dephasing the first record, dephasing conditioned on the last position, and a position phase depending on slot number. The scaled moment and distance divide by $s$. |
| [checks.txt](checks.txt) | Recorded matrix checks including both sector detectors and the full gated path. |

Only the first table uses the arithmetic window. The remaining tables test identities on normalized two-level examples with ratio $3/2$ and unit coupling. Their signal sizes are separate from the [arithmetic estimates](timing.pdf#page=12).
