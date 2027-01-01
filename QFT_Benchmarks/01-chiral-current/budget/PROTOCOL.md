# Fixed-budget chiral test • design before unblinding

Use the [first protocol](../PROTOCOL.md) as the accuracy reference. The held-out file has SHA-256 digest `62170e990a8a2bb2f9c1e75021a8320aa912a367c4b61dce5a7d918c3be07c4c`. Its independent generator was given ranges but the receiver designer has not opened the parameters or scores. The published pulse from the first study was used for a pilot.

## Holdout and endpoints

Twenty independent draws of two signed Gaussians in log position. Amplitudes are uniform in [0.85,1.25] and [−0.90,−0.55], centers in [−0.35,0.05] and [1.15,1.60], widths in [1.04,1.18] and [1.19,1.35]. No parameter fitting. For each, use 16 separate count experiments, NumPy default_rng seed 731042 for the batch. No retries on exhaustion, no averaging the 16 reconstructions into one.

Use relative weighted absolute density error on the same 399 interior cuts. Keep negative estimates. A run passes at **less than 5%**. The primary test passes if at least 95% of all 320 runs pass and at least 14 of 16 pass for every source. Exhaustion counts as failure. These are empirical criteria.

Also report how many runs reach the previous single-source score of **0.382624%**. Compare paired errors to the unmodified ideal receiver for each new source. Report the percentage with added error at most 0.1 percentage point. These stricter comparisons are descriptive and distinct from the 5% test.

## Fixed allowance per complete field reconstruction

* Retain 36 octaves with eight rational midpoints each. Use the two-level ratio 2 and the eight ratios (17+2r)/16. Combine 6j doubling qubits and one small ratio for octave j, at most 211 conditioned qubits at one contact. The first conditional filter pairs (3/8,1/2] with its double. The others pair (1/2,33/64] with its dilate. The first source requires even finite coordinate, the others divisibility by 16.
* Take N = 262,144 binary outcomes for each of two quadratures per retained ratio. Budget per setting is 6,400N raw records for the small ratio and 80N times 6j records for the doubles. Form 16N candidate strings, retain the first 2N matched pairs and use at most 2N dyadic preparation attempts to obtain N final measurements. Total cap **2,234,725,171,200 raw records**, 150,994,944 accepted binary outcomes. Simulate the exact independent count laws by binomial sampling. No physical apparatus or individual gate execution is claimed.
* Source rotations use local dyadic success entries with 18 fractional bits. The receiver gets two 19-bit counts per label. Invert only on the small-angle branch, saturating the noisy normalized radius at 0.99. Retain the prior 64 probes, 401 cuts and covariance noise of 1e-9. Use the original 2,048-octave vacuum as an explicitly supplied, computed calibration, rounded with the response tables to 44 fractional bits. Round the synthesized first moments to 30 fractional bits. Use the previous entropy and curvature routines unchanged.
* The input device receives the same spectral source convention as before. The readout measures global quadratures and reuses the resulting estimates for all cuts. It is a new protocol for estimating the Gaussian target. It requires controllable modular transitions, storage and joint controls. It does not physically realize the previous full set of local algebras.

## Secondary tests

Hold the decoder fixed. Vary shots across powers 10, 12, 14, 16, 20, 22 with seeds 731042 plus the power. Vary source entry precision across 6, 8, 10, 12 and 16 bits with seeds 831042 plus the bit count. Vary first-moment precision at 12, 16, 20 and 24 bits on exactly the primary counts. Compare an ideal infinite-shot prediction with finite source precision and the exact original untruncated receiver. Test the loss of the imaginary quadrature, and contrast a common estimate with independently perturbed cut readings. Report what fails. No additional runs select the primary result.

The budget is an experimental choice. The intrinsic question is whether the existing axioms require comparable recovery for every permitted preparation. A single successful implementation would establish only possibility under the listed access assumptions.
