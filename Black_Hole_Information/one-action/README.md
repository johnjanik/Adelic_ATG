# Adelic ATG | One field, two measurements of gravity

This is the source and computation package for the 16-page research note *Does one arithmetic action fix the gravitational coupling?* It is standalone. The reference construction is [Adelic_ATG at 8a1a38a](https://github.com/johnjanik/Adelic_ATG/tree/8a1a38a3b4674dc0210cb537c2d02ca506607885).

The calculation asks whether the force between distant sources fixes a local change of transverse area. Pages 2–6 define the level shift, prime transport, trial action and candidate area. Pages 7–10 compare the static interaction with a null pulse. Pages 11–13 prove a test using one uniform perturbation and classify a family under exact locality. Pages 14–15 examine changing backgrounds and the extra tensor structure in four-dimensional gravity. Page 16 gives the source references.

This is a scalar effective model. The sheet source and the identification of a heat measurement with a candidate area are assumptions for the test. A match at beta = 8 does not derive a horizon or the absolute entropy of a black hole.

## Reproduce the results

Run in a writable copy of this directory with Python 3.10 or newer. Leave assertions enabled. The tested versions are NumPy 2.3.5 and SciPy 1.17.0. The first command recomputes all five CSV files and prints the checks. The second also rebuilds the two vector figures with ReportLab 4.4.9. The bundled figures are sufficient for LaTeX.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_action.py
OPENBLAS_NUM_THREADS=1 python3 -B check_action.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error one-action.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error one-action.tex
```

Compare with `checks.txt`. The last line reports success. Small floating-point differences can occur across platforms. Use a TeX Live installation with Mathpazo and the packages in the preamble. Figure generation uses Liberation Sans when available and falls back to Vera.

## Read the data

Each finite calculation restricts the action to one prime valuation difference. The bins at ±K collect the full tails. Individual masses before aggregation are (p−1)p^(−|j|)/(p+1). Edge weights use the actual boundary masses. The script sums the rate series through j = 200. The force and pulse tests use Λ = 1 and g = 1/4.

- `cubic.csv` compares the previous operator with the Hessian of the new cost for primes 2 and 3 at K = 12. The code also checks two different homogeneous transport costs.
- `force.csv` gives the scaled interaction between normalized disjoint even-numerator and even-denominator cells at R = 0.5 to 64. The calculation compares K = 36 with K = 24.
- `pulse.csv` uses flux 2f on (0,1) with f equal to three on the even-numerator cell and zero elsewhere. At K = 6, u = 0.6, beta = 8 and amplitude 0.02, backward trapezoidal integration with Picard iteration compares 36 and 72 intervals per axis.
- `response.csv` tests the two cells at K = 12 through heat time 100000. Quadrature uses 36 and 54 Gauss-Legendre nodes with an exponential tail bounded by exp(−44) in these examples. The measured ratio uses the force at R = 64.
- `backgrounds.csv` compares pointwise and global source normalization at K = 12 on a nonuniform background.

The finite tests illustrate the analytic arguments. They cannot certify the identities on all arithmetic modes.
