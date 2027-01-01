# Adelic ATG · Black Hole Information

## Does modular energy change the area?

This is the source and verification package for a standalone 13-page research note. It builds on [Adelic_ATG, revision 8a1a38a](https://github.com/johnjanik/Adelic_ATG/tree/8a1a38a3b4674dc0210cb537c2d02ca506607885), especially Foundations 38, and on the earlier study *What can Adelic ATG derive about a horizon?* No checkout is needed to reproduce the calculations.

The note tests the continuous fluctuation representation with residue labels. The original recurrent arithmetic clock and this particular limiting experiment have different modular properties. Pages 2–5 give the response and its dependence on preparation. Pages 6–7 show how an arbitrary response coefficient can be built into a family of metrics. Pages 8–11 test propagation and its sensitivity to finite arithmetic resolution. Page 12 states what an independent gravity calculation would have to establish. The references and oscillator example are on page 13.

The [later chiral study](../../QFT_Benchmarks/01-chiral-current/entropy/README.md) identifies the sign-mixture Holevo term on page 4 as a limit of ordinary entropy differences and constructs a pure perturbation with signed stress. The [conditional theorem](../../QFT_Benchmarks/01-chiral-current/entropy/entropy.pdf#page=9) tests the geometric response against the generalized second law.

## Reproduce the checks

Run these commands inside a writable copy of this folder with Python 3.10 or newer, NumPy and SciPy. Keep assertions enabled. The script regenerates the four CSV tables.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_response.py
```

With ReportLab installed, the following also redraws both vector figures. The supplied copies allow a TeX build without Python. Tested with NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_response.py --plot > rerun.txt
```

The original output is in `checks.txt`. Small changes in trailing digits can occur with different linear algebra libraries. The plotting script uses Liberation Sans when present at its Linux path and otherwise uses ReportLab's Vera fonts.

| Table | What is checked |
|---|---|
| `pulse.csv` | Fourier normalization, the right half-line relative entropy, the signed full modular mean and the recovery of the energy density by two cut derivatives. |
| `sign.csv` | A displaced thermal oscillator and its equal mixture of opposite displacements. Truncations of 40 and 72 levels are compared. The reported energies are increases above the reference. |
| `areas.csv` | The chosen metric response at cuts −1 and 0 on the even-numerator cell. Five moduli give the same result. The input column assigns the freely chosen number η/(8π). |
| `tails.csv` | Distance times the static scalar response, calculated by spectral integration and checked against direct quadrature. The uniform-source column averages all pairs of the three cells at scale one. |

The oscillator illustrates a limiting theorem whose proof is on page 5. A fourth-order estimate for one oscillator gives no uniform field estimate. The new metrics and scalar equations are comparison examples. Their free coefficients are independent of the observed modular inclusions. No value of Newton's constant is inferred from these data.

## Build the research note

Use pdfLaTeX with the usual TeX Live LaTeX, mathematics, graphics and recommended font packages. Run twice for cross-references and bookmarks.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error modular-response.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error modular-response.tex
```

The output is `modular-response.pdf`. The equations use natural logarithms and units with the speed of light, reduced Planck constant and Boltzmann constant set to one.
