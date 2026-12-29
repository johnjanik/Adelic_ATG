# Must the local response to modular motion be linear?

[Manuscript source](local-response.tex) · [Verification script](check_response.py) · [Figure code](figures.py) · [Recorded run](checks.txt)

The reference arithmetic data come from Adelic ATG revision `fb59c1b`. The manuscript asks what changes when a separate, independently prepared arithmetic record controls each spatial interval. The field may still have correlations across the intervals.

## Results and reading guide

* **Pages 1–7** give five hypotheses for a first-order response. A comparison of relative modular flows has tangent $2K(t)$ for the specified perturbation. The arithmetic state also has a nonzero signed susceptibility. Both statements specify what is compared or measured.
* **Pages 8–10** construct an alternative using nested commutators. It uses the same marks and composes additively on independent marked inputs. Its derivative vanishes both at zero contact strength and at zero modular time.
* **Pages 11–13** explain the obstruction to independent point rotations. In the chiral current model, disjoint local unitaries with faithful independent records in finite von Neumann algebras decouple if they preserve the full field vacuum.
* **Pages 14–21** implement both interactions in bounded intervals with an energy supply. On the $3/2$ pair a signed quadrature responds at order $g$ or $g^5$. Measuring the outgoing arithmetic position difference instead gives order $g^2$ or $g^{10}$. The gain $g$ scales the same marked contact data in the two experiments.
* **Pages 22–27** bound joint record distinguishability when a single spatial layer in a bounded region is subdivided into shrinking separated cells. With one independent arithmetic triple per cell and bounded total field translation energy on the vacuum, even a joint measurement loses the distinction between fixed normal field inputs.
* **Pages 28–30** give numerical predictions, a test with two gains and the remaining question of whether the arithmetic preparation itself selects a detectable modular tangent.

The local construction tests specified waveforms. It does not establish suppression of all faster signals over many encounters, identify translation energy with tensor height, or determine a universal physical speed.

## Reproduce the study

Use a working copy of this directory. The script writes the five CSV tables here. The optional `--plot` flag also rebuilds the two vector figures. Their checked-in copies suffice for the TeX build.

```sh
python3 -B check_response.py > rerun.txt
cmp rerun.txt checks.txt
python3 -B check_response.py --plot
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error local-response.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error local-response.tex
```

The recorded run used Python 3.12.14 and NumPy 2.3.5. Plotting used ReportLab 4.4.9 and Liberation Sans, with Vera as a fallback. For the paper use TeX Live with the Palatino, Helvetica and Courier packages listed in the preamble. Floating-point residuals and font metrics can vary by platform. The script uses assertions and numerical tolerances, so leave Python optimization off.

## What the checks cover

| Data | Test |
| --- | --- |
| [responses.csv](responses.csv) | 130 rows for the isolated $3/2$ pair at unit width and displacement, with no attenuation for multiplicities. Compares clock quadrature for gains from $0.01$ through $1$, including the small probability differences computed with cancellation avoided. |
| [lists.csv](lists.csv) | 247 nonsingleton subsets of the integers 1 through 8. Tests rank and 1,632 exact marked commutator identities. |
| [rotation.csv](rotation.csv) | 15 comparisons of the Gaussian formula with a separate oscillator number sum using levels 0 through 25. |
| [density.csv](density.csv) | 64 finite matrix examples testing the trace and density comparison in equation (20). |
| [trials.csv](trials.csv) | 39 comparisons of binary relative entropy with its quadratic approximation under independent trial scaling. This is a separate illustrative probe. |

The program also checks the relative modular derivative and independent composition. These computations test formulas in finite examples. The proofs of the infinite-list and shrinking-cell statements are in the manuscript.
