# Adelic ATG | Can arithmetic constraints fix the graviton coupling?

This directory contains the source and numerical checks for a 22-page study in `Black_Hole_Information`. It extends the stress and spin calculation at revision `abe3933`. The source package builds independently of the rest of the repository.

**Result** · The marked-prime comparison model permits a static constraint without a freely propagating scalar. Assume that the only radiation seen by a conserved pulse is the usual transverse traceless spin-two pole. Requiring a causal response along the longitudinal line then fixes the pole strength $\gamma=2g^2$. In a common metric, with the indicated transverse Fourier measure, stress calibration and identification of the area readout, this gives $\lambda=8\pi g^2$.

**What is open** · The existing longitudinal probes also accept a scalar contribution. The same measurements therefore permit different responses to traceless sources. The calculation does not derive an emergent graviton, the identification of the Dirac heat observable with physical area, or black-hole entropy.

## Reading path

| Pages | Question | Finding |
| --- | --- | --- |
| 2–4 | Can a constraint produce the static potential? | Minimizing the marked gradient energy gives the earlier $1/R$ potential. Substituting the old sheet source loses its first moment and produces a singular field. |
| 5–8 | What fixes the relative strength? | The instantaneous terms must cancel at every separation. Laplace uniqueness determines the measured spectral measure at all positive masses. |
| 9–12 | Can separate radiation modes complete the response? | The prime angles support two channels in a limit. Assigning them the shear transformation law gives a causal completion. A uniqueness argument applies to a homogeneous leading term. |
| 13–15 | Can the probes distinguish polarizations? | An entire interval of tensor fractions agrees on static and conserved longitudinal probes. The variation of the heat observable is independently undetermined. |
| 16–19 | Are the original cells separated in space? | At fixed cutoff there is no positive waiting time. In the scaling limit, the measured rates permit at most one finite positive spectral threshold besides zero for a height-independent source with bounded profile norms. A nonzero static limit still has no extra transverse delay. |
| 20 | What restores the transverse delay? | A chosen height-dependent translation phase recovers both $1/D$ and $\delta(t-D)/D$ for $D=\sqrt{R^2+d^2}$. First take the angle limit at fixed cutoff, then remove the cutoff. The two translations remain a choice. |
| 21–22 | What should be tested? | Orthogonal transverse stresses give opposite signs for pure shear and pure trace exchange. Use the same matter variation to test area focusing. |

## Reproduce the calculation

Run in a writable copy with Python 3.10 or later. The reference run used NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9. ReportLab is optional unless regenerating the two vector figures. Use pdfLaTeX with Mathpazo and the packages listed in [constraints.tex](constraints.tex).

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_constraints.py
OPENBLAS_NUM_THREADS=1 python3 -B check_constraints.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error constraints.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error constraints.tex
```

The first command writes all eight CSV files. The second repeats the checks and rebuilds [cancellation.pdf](cancellation.pdf) and [profiles.pdf](profiles.pdf). Compare the log with [checks.txt](checks.txt), allowing for small floating-point differences. The checks raise an exception on failure. The six-weight inversion is particularly sensitive to rounding. The limit statements in the paper are analytic.

## Read the data

The prime computations sum the rate series through 600. The one-prime valuation chains group the two tails at ±24 with their full masses and use the actual crossing weights at the boundaries. The finite examples use $g=\Lambda=1$ unless a cutoff is varied or a ratio is taken.

| Data | Calculation |
| --- | --- |
| [static.csv](static.csv) | For primes 2, 3, 5 and 7 at seven separations, compare the Green kernel and its fourth derivative with 160-node height quadrature. |
| [cancellation.csv](cancellation.csv) | Evaluate the mismatch weight $I(t)=\int_0^1 u^4e^{-tu}du$ and the residual when the tensor strength is halved above height 1/2. The spacing is 0.25 from 0 through 48. |
| [spectrum.csv](spectrum.csv) | Six known masses give a matrix $m_j^3 e^{-r m_j}$ with distance index $r=1,\ldots,6$. Change two positive weights while preserving the signal at the first distance, then recover them from all six. |
| [polarizations.csv](polarizations.csv) | Test five tensor fractions in the two shears, transverse trace and orthogonal stresses. The script also checks 400 seeded random conserved source pairs and their Ricci contractions. |
| [profiles.csv](profiles.csv) | Check four transitions in tensor fraction and 100 upper bounds on the normalized height probe. |
| [delay.csv](delay.csv) | At four primes and eight times compare the Bessel kernel on disjoint divisibility cells with its series using exact height moments. Zero denotes a one-sided limit. |
| [bands.csv](bands.csv) | Test 77 normalized prime chains and compute consecutive ratios of $d_p=(p+1)\alpha_p$. The prime number theorem enters the proof of asymptotic separation. |
| [distances.csv](distances.csv) | At $R=1$ use five transverse separations and six cutoffs. Check the static integral and the smooth time test $t e^{-(t^2-R^2)/2}$ for $t\ge R$. The radial Gaussian transform is computed by 512-node quadrature and the mass integral by 260-node quadrature. The arrival column is the predicted $D$. |
