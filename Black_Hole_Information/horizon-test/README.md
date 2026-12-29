# What can Adelic ATG derive about a horizon?

This standalone investigation uses [Adelic_ATG at 8a1a38a](https://github.com/johnjanik/Adelic_ATG/tree/8a1a38a3b4674dc0210cb537c2d02ca506607885). No checkout or network access is required to run the checks.

- Pages 2 to 5 construct a family of cuts, a relative entropy measurement of transverse fractions and two distinct metric results.
- Pages 6 and 7 separate causality, the physical normalization of area and Newton's coupling.
- Pages 8 to 11 test the spin response of the positive flip outcome and the entropy of finite quantum blocks conditioned on total occupation.
- Page 12 specifies a test for the response of a future emergent geometry to a pulse.
- Page 13 lists the sources. Proofs of the statements about limits are in the text.

## Reproduce

Use Python 3.10 or later with NumPy. The main script writes slices.csv in the working directory. The included checks.txt is the reference output. Enabling --plot requires ReportLab and regenerates the included spin.pdf. Use a TeX Live installation with mathpazo, mathrsfs, microtype, booktabs, fancyhdr and hyperref.

```sh
python3 -B check_horizon.py
python3 -B check_horizon.py --plot
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error horizon.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error horizon.tex
```

## What is tested

- Prime-power residue refinements, a finite height count on a log band and the even-numerator fraction. The test of the limiting fraction uses a finite approximation at height 800.
- A compactly supported pulse. The Fourier integral is evaluated on a discrete grid, then compared with the real-space derivative. The example uses a finitely smooth pulse with enough derivatives for the energy integral.
- The positive flip probability on pure states and direct diagonalization of the full binary density for all occupations through ten sites. The independent incidence calculation through 400 sites uses the expansion of the kernel in subsets of the common support. For subsets of size k, the entry with intersection size h is z^(k-h), where z is gamma squared. Its expansion in binomial(h,u) uses coefficients z^(k-u)(1-z)^u. The degree-i eigenvalue of the incidence product of size u is binomial(k-i,u-i) binomial(q-u-i,k-u), as in [BHI-08](https://github.com/johnjanik/Adelic_ATG/blob/8a1a38a3b4674dc0210cb537c2d02ca506607885/Black_Hole_Information/closure/bhi-08.pdf), pp. 10 and 12.
- Noncommuting three-charge examples compare direct conditioning with the exponentially tilted Gram matrix. The resulting conditional mixture obeys the relative entropy bound used in the proof.
- Kerr differentiation uses horizon radii, three couplings, two masses and six spins. These formulas are external physical benchmarks. No numerical fit to gravity is used to derive the arithmetic entropy rates.

These finite checks do not show that the probe is a black-hole ensemble or that its labels are physical angular momentum. The study makes the assumptions behind each comparison explicit.
