# Can modular consistency protect rejected inputs and cap the transfer price?

[Study](rejection.pdf) · [Source](rejection.tex) · [Checks](check_rejection.py) · [Prior balancing study](https://github.com/johnjanik/Adelic_ATG/blob/9003f2fb5e0b662a027076dce12d9cc94782f155/Black_Hole_Information/balance/balance.pdf#page=23)

**Neither requirement follows in the marked arithmetic model.** A local phase can turn an equal superposition of rejected words into an orthogonal state while leaving the selected dynamics and price unchanged. Conversely, a transfer fixing every rejected input can cost exactly $\log_2 9$ shared amplitude bits. Both obey the [regional modular agreement](rejection.pdf#page=3) with nonzero motion of ordered matter observables.

## What changes the answer?

| Transfer with idle rejected sector | Price in bits | Probability of moving from 01 to 10 at transfer | Balancing information at the middle |
| --- | ---: | ---: | ---: |
| Shared compensation, reversal | $3$ | 1 | 0 bits |
| Separate compensation, reversal | $\log_2 9$ | 1 | 1 bit |
| Separate compensation, rotated interaction | $\log_2 7$ | 0 | 1 bit |

The last column uses equal priors conditional on the two middle positions. The two separate clocks have the same spectrum, activation and [matter measurements throughout the evolution](rejection.pdf#page=7) for the original product preparation. The rotated clock fixes the middle positions at transfer while applying the matter swap with opposite signs. It reaches the [seven-label minimum](rejection.pdf#page=9) with the endpoint exchange and the unresolved middle matter channel prescribed.

If the **full reversal** is imposed, the [classification on pages 17–20](rejection.pdf#page=17) extends the earlier price gap to rational superpositions in the balancing middle space. A price strictly below $\log_2 9$ requires both vectors on the same binary basis ray and the signs on remainder blocks to factor by site. This theorem fixes the binary rejected action. For two superposed vectors the rate lies between $\log_2 17$ and $\log_2 19$.

The comparison keeps the four clock triples as separate sites and all matter at a fifth. It prices the specified rational transfer including remainders. [Intermediate propagators](rejection.pdf#page=10), physical preparation of resources and the [choice of observable algebra](rejection.pdf#page=21) require care.

## Two observable distinctions

- [Rejected coherence](rejection.pdf#page=11). With a sum of two one-site potentials, 0010 and 0001 receive opposite signs without changing the seven-label price. The [original pulse family](rejection.pdf#page=12) also admits undetectable phases acting on coherent inputs outside that family. Even comparing every stationary rejected matrix unit with idle on all replicas leaves an [occupation-dependent phase](rejection.pdf#page=14) under the common clock.
- [Which endpoint was prepared?](rejection.pdf#page=22) Start separately at 00 and 11 with tracial matter. Measure the probability of 01 at $t=\frac12\arccos(1/\sqrt3)$ in units where transfer occurs at $\pi/2$. The separate reversal gives a difference $1/(2\sqrt3)$ and the rotated clock gives zero. For any autonomous interaction with exact endpoint exchange, a nonzero contrast forces both middle transitions. With separate balancing words and literal idle rejection this implies at least nine labels. The test uses a retained endpoint label and an intermediate clock read.

## Reproduce

In a writable copy of this directory, with Python assertions enabled, run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check_rejection.py --plot > rerun.txt
cmp checks.txt rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode rejection.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode rejection.tex
~~~

The reference run used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. [Figure code](figures.py) uses Liberation Sans with Vera as fallback. It produces the [transition plot](cuts.pdf) and [failure tests](failures.pdf). Last digits of numerical comparisons may vary with libraries.

| File | Calculation |
| --- | --- |
| [checks.txt](checks.txt) | Assertions and maximum numerical discrepancies for both hidden signs |
| [endpoints.csv](endpoints.csv) | Endpoint contrast, total middle probability, lower bound on transition probability and actual value for five rotations |
| [paths.csv](paths.csv) | Clock probabilities in units of $\pi/16$ and discrepancies in the matter output for the positive sign |
| [rotation.csv](rotation.csv) | Rational transfer entries, middle transition probability and exact price near the zero of the transition |
| [overlap.csv](overlap.csv) | Entries, ordered commutator norms and least eigenvalues of active restricted ratios before normalization |
| [failures.csv](failures.csv) | Local cylinders guaranteeing failure, connected components of tested flips and missed words |
| [extensions.csv](extensions.csv) | Exact prices after refining each remainder using the conserved position sign |
| [prices.csv](prices.csv) | Six rational cuts per pair of balancing vectors. The labels a, b, u, v and r represent $(1,0),(0,1),(3,4)/5,(-4,3)/5,(12,5)/13$ in the basis 01, 10. The last two columns bound $2^{c_{\rm amp}}$. |
| [signs.csv](signs.csv) | All 32,768 normalized signs grouped by ranks of the two mixed cuts of the sign table. The last column gives the resulting lower bound on the transfer base. |
