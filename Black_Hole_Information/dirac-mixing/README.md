# Adelic ATG · Black Hole Information

## Can the calibrated Dirac operator give a universal force?

The 15-page note and computations are a standalone companion to [Adelic_ATG at 8a1a38a](https://github.com/johnjanik/Adelic_ATG/tree/8a1a38a3b4674dc0210cb537c2d02ca506607885), following the horizon and modular response studies. No checkout or network connection is needed to build this document.

### Reading guide

* Pages 2–3 test direct propagation by the signed Dirac operator and establish a restriction on regular positive propagation on the original residue space.
* Pages 4–7 derive the distribution of normalized arithmetic height, extract the residue map of a marked prime, and prove that the common invariant functions are constants. The choice of a positive quadratic form at fixed height and fixed modular frequency is explicit.
* Pages 8–10 compute the trial static scalar Green function. The height limit precedes the large-separation limit. Convergence is for each fixed pair of profiles originally independent of height.
* Pages 11–14 use the same low-mass coefficient to test a candidate for transverse area. The geometric interpretation and the matter coupling are separate physical inputs. Equating the two inferred couplings by hand would be circular.
* Page 15 lists links to the relevant Foundations notes and describes the finite calculations.

### Run the checks

Use a writable copy of this directory with Python 3.10 or later, NumPy and SciPy. Leave assertions enabled. The script regenerates the CSV files. It has been tested with NumPy 2.3.5 and SciPy 1.17.0.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_mixing.py
```

To also regenerate the three vector figures from the data, use ReportLab (tested with 4.4.9). The original output is in `checks.txt`. Last digits can vary with the linear algebra library.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_mixing.py --plot > rerun.txt
```

| File | Contents |
|---|---|
| `packets.csv` | Joint total variation error for four intervals of the normalized height and all 24 primitive cells modulo six. The last three columns test the shift by two on the original height windows. Their limits are 1/√2, √2/3 and 1/(6√2). |
| `residues.csv` | Galerkin compressions of the edge form at four moduli using the first four primes. The even-denominator energy is half the measured prime-two rate. |
| `potential.csv` | Distance times the Green function for normalized numerator and denominator profiles. The same-cell terms use the numerator twice. The uniform column uses the constant profile. |
| `mass.csv` | Scaled Green functions over one doubling of the distance in the constant channel. The dyadic mean and first Fourier coefficient are checked independently. |
| `area.csv` | Two complementary cell areas from matrix exponentials and radial quadrature, compared with their analytic limits. Tests also check the linear response and renormalization of sources with the perturbed area. |

The potential and heat calculations take the trial mass scale equal to one. On functions of one valuation, only its own prime contributes. The finite edge matrices group the extreme valuations into two tail cells. The response computation compares tail thresholds 24 and 40. The area calculation uses 16, unit integrated pulse before scaling, amplitude 0.02, and quadrature orders 40 and 56. Its integral uses the smaller of the heat time and 44 as upper endpoint after substitution. The neglected operator norm is at most exp(−44) since the radial weight is at least one for all tests. The finite experiments test the formulas. The limiting statements and the infinite-prime ergodicity result use the proofs in the note.

### Build the PDF

The three vector figures are included, so there is no Python prerequisite for this step. Use pdfLaTeX with TeX Live's standard mathematics, graphics and recommended font packages.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode dirac-mixing.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode dirac-mixing.tex
```

The output is `dirac-mixing.pdf`. The second run resolves cross-references and bookmarks.
