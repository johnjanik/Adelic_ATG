# Can arithmetic matter use another sector to send a signal?

[LaTeX manuscript](conversion.tex) · [Local conversion checks](check_conversion.py) · [Position monitoring](monitoring.py) · [Figures](figures.py) · [Recorded run](checks.txt)

**Conditional answer** · The original marked arrows supply a reversible gate. With the stated local realization and independent control of the marks, a laboratory can encode and read a bit on one matter arm while another arm carries it. Its limiting probability difference is nonzero on each occupied velocity ray. The exact upper endpoint has zero limiting contrast. An autonomous implementation from the aggregate coupling alone remains open.

The arithmetic baseline is revision `a52c434`. The speed units refer to one oriented null line in the current model. None of the numbers is a calibration in metres per second.

## The experiment

1. Select the low and high cells using the factors of the joint steps at 2 and 3. The third arm reverses the order of the labels. The gate exchanges just the configurations `000` and `111` and fixes the rest, including the inactive cells.
2. To encode a bit, apply the gate or the identity to the input arm with two fresh local reference records. Set those records aside without conditioning on the outcome.
3. Apply the same gate to the three transmitting arms. They propagate independently. Apply it once more at the far end and read a single position event on the input arm.

The two input choices differ only at step 2. The three calls cost at most $3\log_2 5$ shared amplitude bits at unit price per tensor site. This includes the reversible gates on the finite labels. Copying the output event to a separate pointer adds at most one bit. The calculation takes the local reference records, physical access to the gates and the intervening propagation as supplied.

| Send and read | Only arm with early support | Limiting contrast bound |
| --- | --- | --- |
| Tracial arm $B$ | Arithmetic arm $C$ | $>1.247\times10^{-15}$ |
| Arithmetic arm $C$ | Tracial arm $B$ | $>3.292\times10^{-14}$ |

These are two tests with the fast arm assigned coefficient one and both others one fifth. The indicated speed is about 1.00561346. The other arms have maximum speed below 1.004476. The probability bounds use a lower bound on one atom's mass and are conservative. A positive contrast may be very difficult to resolve.

## Reading guide

| Pages | Question |
| --- | --- |
| 1–5 | What are the finite cells, exchange, setting, readout and exact gate price? |
| 6–11 | How does an aligned receiver see the thermal modes, and why can the two conversions never cancel the signal? |
| 12–16 | Why does the contrast vanish at the upper endpoint? How do the speed gap and the required number of repetitions depend on sensitivity? |
| 17–18 | How far ahead of the input arm is an explicit signal, and how were the probabilities tested? |
| 19–20 | What can be recovered from the original coupling? Which exact internal sectors cannot be connected by the allowed controls? |
| 21–23 | How does cosmic expansion differ from a local velocity? What changes if an environmental record is refreshed during travel? |
| 24–28 | In a separate frequent-measurement limit, how much does recording internal arithmetic positions suppress the spectral edge? |
| 29–30 | What does a six-digit record at 31 predict, and what would be needed to connect the two experiments? |

## Position monitoring and apparent slowing

In the one-particle model the optimal excess of the upper speed above one after arbitrarily frequent sharp measurements with at most $m$ position labels has order $m^{-3}$. This allows arbitrary measurable cells. Reading the first nonzero digit at a prime attains the order and can require unbounded digit depth.

For finitely many real thresholds and ordinary bounded-depth residue tests the original supremum survives. With six digits at 31, the spectral weight outside $1\pm7.529\times10^{-6}$ is less than $5\times10^{-9}$. This estimate assumes the frequent-measurement limit. No process that selects such monitoring from the local exchange has yet been derived.

This offers a mechanism for changing which speeds carry significant weight. Keeping a fixed cosmological scale factor and identifying speed one with today's light speed, the earlier maximum could raise the comoving signal distance by at most 2.238%. The model has no derived cosmological scale factor, redshift, photon dynamics or age calibration.

## Reproduce the checks

Run in this directory with Python 3 and assertions enabled. The numerical checks use the standard library. The command below overwrites the five tables. The recorded run used Python 3.12.14.

```sh
python3 -B check_conversion.py
```

The two vector figures are included. Regenerating them uses ReportLab 4.4.9 and Liberation Sans, with Vera as a fallback. Use pdfLaTeX with the packages in the manuscript preamble. A second pass resolves the links.

```sh
python3 -B check_conversion.py --plot > rerun.txt
cmp rerun.txt checks.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error conversion.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error conversion.tex
```

| Table | Calculation |
| --- | --- |
| [Gate](gate.csv) | Full 27-label permutation with inactive label 2. The three cut ranks are computed over the rationals. |
| [Bounds](bounds.csv) | Positive lower estimates from (8) for each ordered pair of arms, the satellite mass bound and the direct term at speed one. The stronger isolated bounds use (13). |
| [Contrasts](contrast.csv) | Six directed routes with the direct path and third arm removed, at trial atom masses. These are variable-mass diagnostics. |
| [Monitoring](monitoring.csv) | Fourteen primes. The retained numerators, lower and upper excess, tail estimate and both bounds scaled by the cube of the number of labels. |
| [Depth](depth.csv) | For each prime, upper estimates on the exceptional weight in (18) at depths 1 through 12. |

All printed decimals are rounded. The stated contrast and spectral enclosures use rational inequalities before display rounding. The script compares the closed formula with 375 exact rational and 375 floating population calculations, then checks the oscillator probabilities by an independent beam-splitter expansion. The 1,386 digit-filter checks and eight multiplicity tests validate finite enumeration. The limits and general theorems depend on the proofs in the manuscript and await independent review.
