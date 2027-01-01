# Test design fixed before opening the asymmetric pulse

The source generator has SHA-256 digest
`c2c94d9e5b279a8d672e159ccadb50281e01eaa74083b04ab18615ad913ab2bb`.
It was prepared separately. The class is a signed sum of two displaced Gaussians in log position. The experimenter specified ranges for centers and widths. The specific coefficients, locations, widths and energy profile were withheld during receiver design. A single unit-width log Gaussian and the compact polynomial were used for exploratory calculations.

**Prediction.** The source supplies just its complex log-coordinate spectrum to the arithmetic correlation simulator. The inference routines receive the vacuum two-point matrix, displaced first moments, calibrated extra noise and cut locations. Neither the density nor a local stress integral is used to construct relative entropy.

| Setting | Primary run |
| --- | --- |
| Probes | 64 real Laguerre smears, decay 2 |
| Positive arithmetic ratios | 2,048 octaves with 8 rational midpoints per octave |
| Log cuts | −5 through 5 at spacing 0.025 |
| Added Gaussian covariance | $10^{-9}$ times the real vacuum covariance |
| Score | Weighted relative absolute error of the density on the 399 interior cuts |

The primary score in [receiver.py](receiver.py) uses half the distance between neighboring cuts as the integration weight. An error below **5%** passes this numerical benchmark. There is no clipping, rescaling, alignment, extrapolation or selection of the best run. Evaluate height, probe count, noise, cut spacing and sampling density separately. Keep failures visible. The tolerance is a practical design target.

**Checks.** Reproduce the two known interval entropies. Verify the entropy calculation on a thermal oscillator, check arithmetic ordering, test the equal sign mixture and compare with the original primitive-height rule. Use the known continuum half-line entropy only after inference. These are ideal Gaussian correlation tests in the selected representation. No claim of bounded ATG preparation cost, finite-replica convergence in relative entropy or statistical performance is made.
