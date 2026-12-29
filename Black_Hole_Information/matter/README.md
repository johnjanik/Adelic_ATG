# Can matter change an arithmetic position probability locally?

**Short answer** · The original trace and arithmetic state allow a three-copy exchange that changes the position law beyond any mixture of target rotations. A finite-energy interval realization exists for the selected contact. Its detector moves under the surrounding half-line modular flow. Keeping the original positions stationary under that flow forbids a localized change, even for an open interaction.

[LaTeX manuscript](matter.tex) · [Calculation](check_matter.py) · [Figures](figures.py) · [Check output](checks.txt)

## One measurement that separates the possibilities

Take the target at the arithmetic state $\psi$, the second arm at the trace $\tau$ and the third at $\psi$. Restrict marked arrows to the disjoint cells on page 3. Simultaneous marked time permits the resonance $2\cdot2=4$. Rotate the two configurations $(0,0,1)$ and $(1,1,0)$, where the two levels on each arm are related by its marked arrow.

At full exchange the probability of $x_\infty\le 1/2$ increases from $0.28436351$ to $0.28450248$. The original probability was already maximal among target unitary rotations because this event selects the highest values of the reference density. The increase equals the minimum total-variation distance to any randomized target rotation. Trace and arithmetic clocks differ, so conservation of the simultaneous marked clock permits this transfer without any decrease of the full product-state modular energy.

The experiment uses the resonance familiar from quantum absorption refrigerators. The chosen arms, angle and local realization have yet to be selected by ATG. Cooling on these pages refers to a decrease of target modular energy. No black-hole temperature, physical matter coupling or gravitational law is inferred.

## Reading guide

| Pages | Question and conclusion |
| --- | --- |
| 2–6 | Three independent copies are minimal for lowering target modular energy with deterministic resonant unitaries and only the two given input states. The exponent $1/2$ balances this contact and varying it gives a signed derivative. |
| 7–8 | Opposite-arrow coherence gives a second, separable mechanism with fixed input positions. In the independent experiment, replication at fixed information leaves a position signal invisible to each fixed word of the old fluctuation fields. |
| 9–12 | In a positive translation representation, invariance under one modular dilation puts an observable in every later half-line. Equation (6) controls a finite signal under approximate invariance, bounded entropy, bounded energy times length and small leakage. |
| 13–14 | A current measurement attains the order of the exponential energy cost in (7) at bounded relative entropy. This is a positive contraction with two outcomes. Sharp position projections are a separate class. |
| 15–20 | Six oscillator modes and continuous intra-cell labels represent the three selected contact algebras locally. The exchange has finite null energy. A second realization varies the auxiliary occupations with a fixed target detector. |
| 21–24 | Every independent matter position law differing from the reference is detected by some resolved exchange. The local detector has a strictly positive lower bound on its modular motion. Choosing one universal matter coupling remains open. |

## Reproduce the calculations

The numerical checks use Python 3, NumPy and SciPy. Redrawing the four figures also uses ReportLab with Liberation Sans or the included Vera fallback. The recorded versions were Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9. Run in this directory. The first command replaces the nine tables. The second also redraws the plots.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_matter.py
OPENBLAS_NUM_THREADS=1 python3 -B check_matter.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error matter.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error matter.tex
```

The bundled vector figures suffice for the PDF build with TeX Live, Mathpazo, Helvetica, microtype, booktabs, fancyhdr and hyperref. The manuscript references the arithmetic baseline at `02efbc0`. In a checkout the earlier studies are in sibling directories and the numbered foundations are under `atg/`.

## Data and conventions

All logarithms are natural. Angles are in radians, the interval length is $L$, and $E$ is the null translation energy. The last digits of floating-point diagnostics can depend on the machine.

| Table | Check |
| --- | --- |
| [transfer.csv](transfer.csv) | 123 rotations of a 27-state restriction. Checks the three marked energy changes, the two relative entropies, the probability threshold and total variation. |
| [repeats.csv](repeats.csv) | 45 repeated contact examples from transition matrices and the exact relaxation law. |
| [correlation.csv](correlation.csv) | 39 four-phase separable mixtures at three readout angles. Compares the cost with the entropy of the measured positions. |
| [replica.csv](replica.csv) | 20 finite-copy tests of the score limit and a mixed moment. Uses the one-site rotation generated by the restricted arrow at three and its adjoint. The image at three meets the image at two in a set of mass $\log(4/3)/(36Z(1))$. The computation evaluates exact product formulas. |
| [modes.csv](modes.csv) | Two sets of oscillator ratios, squeezing parameters and Fourier moments for the two local experiments. |
| [contact.csv](contact.csv) | 25 angles and 300 thermal commutators. Compares the occupation formula with a direct sparse action on the two configurations and their one-step neighbors. |
| [signal.csv](signal.csv) | 61 preparations around the balance point. The detector includes the fixed exchange. These are incoming preparation costs. |
| [bands.csv](bands.csv) | 72 checks on synthetic log-momentum arrays for the spectral step of (6). |
| [dilation.csv](dilation.csv) | 15 logarithmic widths. Computes coherent bias, doubling defect and log energy cost. Uses the Fourier series of the squared waveform derivative for an independent energy check. |

The arithmetic sums through 96 shells are compared against 64. The oscillator Fourier integrals use two cutoffs and Parseval checks. The numerical tests illustrate the analytic results. They do not certify an optimal realization, a finite-height implementation or the selection of a physical trace observable.
