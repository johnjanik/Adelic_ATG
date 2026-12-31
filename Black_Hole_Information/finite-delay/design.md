# Finite-delay validation design

Before validation I tried two million proposals at a starting precision of twelve bits (seed offset 360611) and two million at eight bits (offset 412750). The eight-bit experiment in [pilot](pilot/bounds.csv) has a larger spread but suggests the sign survives. Use the eight-bit design with a fresh 100 million proposals in [draw.py](draw.py). Keep the test and the outcome even if the prediction fails.

Use the original density cuts at 1 and 3/2. Both local positions round upwards to dyadic endpoints. Keep every pair, every overlapping orbit, and every change of the two masks from eight bits through the limiting tests. Use the original prepared clock and the positive delay contrast of the two opposite pulses, divided by twice the delay. Include its limiting slope at zero. No conditioning on observing the low outcome.

The prediction is a strictly negative upper bound throughout strengths [998,1002], delays [0,1/2] and all these precisions. Use [response.py](response.py) with 7 strength nodes and 4 positive delay nodes, absolute score bound 0.8, interpolation allowance 2e-9, and Bernstein coefficients. Bound two simultaneous envelope means and the 18 point means with two tails each, using log penalty 12 and tilt 0.5. The ideal independent-sampling risk is at most 40 exp(−12) < 0.00025. This budget concerns sampling error under the model. Floating point and pseudorandom implementation require separate checks.

The finite local test on four strongly coupled positions will be analyzed separately by deterministic interval arithmetic.
