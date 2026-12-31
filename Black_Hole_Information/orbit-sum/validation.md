# Independent validation design

The initial estimates in [pilot](pilot/) used seed offset 64103900. Their role was to locate a crossing and develop the checks. Use a separate set of 202 million addresses with offset 93547200 for the reported validation. Both sets use four groups per source and the counts in [sample.py](sample.py). Run the same matrix formulas, the same pulse grid and the same calibration calculation. Retain the outcomes even if any proposed sign fails.

## Statistical predictions to check

- For each address sign, the first-doubling ratio at 998 lies below 1/81 and the ratio at 1002 lies above it.
- The sum on all occurrences of the three oriented marks is positive at 140, negative at 400 and negative throughout the closed interval [998,1002].
- Throughout that interval, three-position orbits give a positive contribution to the marked sum. Orbits with at least four positions give a larger negative contribution.
- Counting all embedded loops in the original two orders, with their actual multiplicities, gives a positive sum on that interval and a negative sum at 400.

Use the bounds in [envelope.py](envelope.py) with log penalty 13, threshold 3 per marked edge and 9 per combined loop statistic, and the population interpolation on nodes 997 through 1003. The calibration uses the four entries on each of 11 grid points with both signs and the bounds in [calibrate.py](calibrate.py). There are 88 calibration quantities and 90 current quantities with two tails each, fewer than 400 one-sided tests. The ideal independent-sampling risk bound is below 0.001. This controls sampling uncertainty under the ideal law. Pseudorandomness and floating-point implementation are checked separately.

The sum over all rising pairs is a further estimate with standard errors. It is outside these simultaneous bounds. No uniqueness of the calibration root is assumed.
