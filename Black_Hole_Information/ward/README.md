# Adelic ATG | Can arithmetic symmetry select the gravitational Ward identity?

This 24-page study follows the [calculation of collective shear](https://github.com/johnjanik/Adelic_ATG/tree/c70e7274f52e37ad0c80c3f85ba5018a2deedf36/Black_Hole_Information/shear). The manuscript, proofs and numerical checks use revision `c70e727` as the arithmetic baseline. The source package builds on its own.

**Answer for the current construction** · The arithmetic state fixes a phase Ward identity. The modular cuts of the selected continuous limit supply affine motion on a null sheet. Its normal derivative in a bulk field theory remains undetermined. The marked-prime dynamics also obstruct the required transverse motion if the boosts act by cut phases on the original records.

**Conditional result** · Consider one symmetric tensor in four dimensions with a local homogeneous two-derivative quadratic action. Five rational null rays suffice to test its gauge identity. With translations and balanced dilations on the ten pair screens and two independent global boosts, one further dilation with a nonzero volume variation selects the linearized Einstein operator up to scale. A common matter stress, force metric and geometric area readout would then give $\lambda=8\pi g^2$. The arithmetic construction supplies no proof of these identifications.

**Counterexample** · The same action on a sheet admits an extension preserving four-volume. A positive-energy scalar can then propagate along with the two shears. One such model reproduces the earlier static mass and conserved longitudinal tests and gives $\lambda=4\pi g^2$ for traceless radiation.

## Reading path

| Pages | Question | Result |
| --- | --- | --- |
| 2–3 | What can the clock see? | Two bulk vector fields agree on the sheet and preserve its affine brackets. Their divergences differ. |
| 4–6 | How many directions test a gauge symmetry? | Translations and tangent dilations on five rays force the full off-shell Ward identity. Four independent rays can miss a quadratic term. Opposite tangent and normal rescalings enforce only the volume-preserving identity. |
| 7–8 | What fixes the cone and trace? | The full identity leaves a symmetric matrix of ten coefficients. Two boost subgroups fix the Lorentz form. In the balanced model a single transverse plane wave tests both extra coefficients. |
| 9–12 | What would the field do? | The density obeys a constraint and the two traceless modes obey wave equations. The static force calibrates null focusing. A scalar counterexample and numerical stability test give the limits of this result. |
| 13–18 | Can a cut generate the required null rotation? | A mark phase can transfer probability at most $8(r-1)/(r+1)^2$ to the excited sector at a prime $r\ge5$. One such prime controls a positive band at large scale. At bounded relative entropy a successful boost has to move arithmetic height. |
| 19–20 | Is full coordinate gauge symmetry the only possibility? | Local Weyl symmetry with a trace-free matter coupling can remove the scalar. A positive trace mass can also leave exactly two long-range modes. These are different mechanisms. |
| 21–22 | Does entropy give the trace a mass? | A directly observed relative cell weight has a sharp cost even with hidden variables. A response through height and prime differences can have vanishing cost on the same probability space. The map from the physical trace to these records is missing. |
| 23–24 | What would decide between these cases? | Test height motion, the normal derivative of the metric response and the low-momentum sensitivity of the measured probabilities. |

## Reproduce the work

Use a writable directory and Python 3.10 or newer. The reference run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9. ReportLab is optional for numerical checks. The manuscript uses pdfLaTeX, Mathpazo and the packages in [ward.tex](ward.tex).

```
OPENBLAS_NUM_THREADS=1 python3 -B check_ward.py
OPENBLAS_NUM_THREADS=1 python3 -B check_ward.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error ward.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error ward.tex
```

The first command runs [the finite checks](check_ward.py) and rewrites nine tables. The second repeats them and calls [the plotting code](figures.py) for [the two lifts](lifts.pdf), [the transfer bound](cost.pdf) and [the momentum moments](moments.pdf). Compare the log with [checks.txt](checks.txt). Failed checks raise an exception. Expect small numerical differences across software stacks. The continuum results use proofs in the manuscript.

## Numerical record

| Table | Calculation |
| --- | --- |
| [clock.csv](clock.csv) | Exponentiate 96 Gibbs source matrices at fixed coherence. The table gives one row for each sweep over eight phases. |
| [ranks.csv](ranks.csv) | [Construct the integer equations](ranks.py) for eleven Ward systems. Reduce modulo two primes and compare with singular values of row-normalized real matrices. |
| [symbols.csv](symbols.csv) | Test the constrained density, gauge directions, two independent shear tensors and divergence on 150 covectors. |
| [exchange.csv](exchange.csv) | Hold the far force fixed while varying the tensor fraction. Compare the normalized response at 13 angles and the focusing ratio for each of five fractions. |
| [bands.csv](bands.csv) | Use 44 primes from 5 to 199. The measured rates sum through 640. Aggregate the valuation tails at ±12 with exact masses and crossing weights. Check the energy interval and the phase attaining the bound. |
| [cost.csv](cost.csv) | At four primes construct the optimal wave functions for 101 transfers. Also compare 800 random conditional vectors to the lower bound. |
| [moments.csv](moments.csv) | Check first and second moments, excited weight and norm displacement for three fixed primes at nine scales. |
| [trace.csv](trace.csv) | Invert the quadratic field operator on the gauge quotient in 40 settings. Check nine contractions per setting and count the null modes before testing their visibility to matter. |
| [scores.csv](scores.csv) | Differentiate relative entropy numerically in two experiments. Use constant and central-level profiles at three primes and five heights. The selector includes the height and the two shift orientations at 2, 3 and 5. |

## Interpreting the rank checks

The field basis uses the ten independent symmetric components in lexicographic order. Each of the 55 upper triangular matrix entries has ten degree-two coefficients. The last two columns of the rank table depend on this convention. Screen covectors are obtained by solving two integer linear equations. A common scale in the two normal derivatives on each screen is immaterial. The last single-dilation test takes the first screen and its first basis covector.

Modular pivots certify lower bounds on rational rank. The nonzero symbols exhibited in the proofs supply the complementary dimensions for the uniqueness results. The singular values estimate stability in coefficient space. They give no uniform control on an inverse near a massless pole. Entropic costs are in nats and do not by themselves measure the arithmetic cost of implementation.
