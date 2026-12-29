# Adelic ATG | Stress, translations and gravitational response

The 16-page study asks whether a conserved stress tensor and a pure massless spin-two response follow from the Adelic ATG construction. The reference operator and modular experiment are in [Adelic_ATG at 8a1a38a](https://github.com/johnjanik/Adelic_ATG/tree/8a1a38a3b4674dc0210cb537c2d02ca506607885). The computations here run independently of that checkout.

## Main results

- **Stress, pages 2–5.** The selected current theory has a normalized global null charge. A local generator of the same current Ward identity in each normalized cell would create a vacuum pair of fixed norm in each channel. The total squared norm diverges under refinement. The comparison action has a symmetric, conserved longitudinal stress without sources.
- **Translations, pages 6–8.** The previous area test requires a cubic identity with a uniform argument. Every linear symmetry of the quadratic and cubic terms must fix that argument on every low-energy band. If the transverse translation and matching errors both vanish in the relative sense of equation (6), the directly massless sector contributes zero to the leading static potential in the uniform source.
- **Angles, pages 9–11.** The mark-preserving circle action commuting with the measured transport is trivial. A sequence of changing prime-unit observables can nevertheless produce angular moments with vanishing transport energy. A free momentum disk can be assigned in that limit. It leaves the helicity unspecified and violates cubic invariance.
- **Tensor benchmark, pages 12–15.** A conserved source admits both shear and trace residues. A pure universal four-dimensional tensor pole and the physical identification of the two measurements would give the desired normalization. A scalar force changes the ratio. The calculation leaves a theory with constraints and separate radiation modes open.

## Reproduction

Run in a writable copy. Python 3.10 or newer, NumPy and SciPy suffice for the calculations. The tested versions are NumPy 2.3.5 and SciPy 1.17.0. ReportLab 4.4.9 regenerates the optional figures. The included vector figures suffice to build the paper with pdfLaTeX, Mathpazo and the other packages in the preamble.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_spin.py
OPENBLAS_NUM_THREADS=1 python3 -B check_spin.py --plot > rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode spin-two.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode spin-two.tex
```

The checks raise an exception on failure. Compare the output with `checks.txt` allowing for small floating-point differences.

| Data | Calculation |
| --- | --- |
| [stress.csv](stress.csv) | Count primitive cells and integrate the two-particle norm for a Gaussian by 120-point quadrature per axis on [0,12]. |
| [arithmetic.csv](arithmetic.csv) | Aggregate valuation tails at ±12, retain edge crossing weights, and test directed jump ratios, uniform shifts and cubic symmetry at five primes. The rate series is summed through 200. |
| [translations.csv](translations.csv) | Compare the rotated real cubic form on a disk with the Bessel integral. Use 48 radial nodes and 96 opposing angular pairs. |
| [static.csv](static.csv) | Check the static Green integral with unit weight and with projected density w(u) = u². Check the lower bound at 300 choices of threshold and fraction. |
| [pole.csv](pole.csv) | Contract conserved four-dimensional sources with the Lorentz metric, project onto normalized shear and trace modes, and test 250 random pairs with fixed seed. |

The figures illustrate conditional calculations. None of the numerical values are observations of a black hole. The limit and symmetry arguments are analytic.
