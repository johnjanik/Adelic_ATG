# Adelic ATG | Can modular information produce two shear waves?

This 23-page study asks whether the arithmetic state determines a constrained density, two propagating shear modes and their relative coupling. It builds on the [constraint and radiation study](https://github.com/johnjanik/Adelic_ATG/tree/f5649bda7d027c5e0ecee2a271cf9bfd530ace23/Black_Hole_Information/constraints). The source package builds independently of the repository.

**What is fixed** · For a selected rational arrow $q>1$, write $\delta=(q-1)/(q+1)$. With no entropy decrease on the prepared pairs, the excess occupation per site $e$ and the mean $00,11$ coherence $s$ obey $e(\delta-e)\ge |s|^2$. This bound is sharp even with arbitrarily many pairs. The modular state also fixes the equilibrium susceptibilities of the specified probes.

**What needs a choice** · Opposite internal angles on two matched pairs and reflection implemented by pair exchange give equal weights in a signed response proportional to $\cos 2(\theta-\phi)$. The angle acts on the probes. No physical rotation or light cone follows from this construction. The reference is a product state and even optimal signals can be separable.

**What stays free** · The same selected null net and vacuum admit additional translations with different spectra. One example has no zero-mass pole. Another has two shear modes at a tuned threshold, with a residue that depends on the radial profile. Both satisfy the extra half-sided condition on constant cuts. Neither construction derives the static gravitational constraint or fixes $\lambda=8\pi g^2$ from modular consistency.

## Reading path

| Pages | Test | Finding |
| --- | --- | --- |
| 2–5 | Which local density follows the signal? | Occupation is fixed on the minimum branch. An exact relative entropy identity measures departure from saturation. The opposite-arrow observable is another stationary candidate. |
| 6–7 | Do permutation symmetry and coherence suffice? | A parity-controlled rotation has excess cost even at linear logarithmic matrix height. At $q=2$ the full one-pair rotation orbit is separable. |
| 8–10 | When do two angular amplitudes appear? | The response of one transition has rank one at one frequency. Two reflected copies give rank two with the correct relative sign. Modular time has no common nonzero angular calibration across primes. |
| 11–15 | Can information lost across two cuts reproduce the stress kernel? | A mixed loss is nonnegative. Pure shear has a negative response on orthogonal stresses. Positive extractions in the stated family require a tensor fraction at most $1/2$. Signed commutators escape the bound. |
| 16–18 | Can positive transport or free pairs isolate a graviton? | The positive scalar form also admits soft higher harmonics. Free pairs with absolutely continuous relative momentum have no atom on the light cone. |
| 19–21 | Can an interaction produce two zero modes? | For radial power $k\ge1$, the example has critical strength $2k/(2k+1)$ and unit-source residue $1-1/(4k^2)$. The example also serves as a test of additional translations on the original null net. |
| 22–23 | What would close the argument? | Derive a common stress source, a dynamical identity selecting precisely the shear null space and a single area response to matter and vacuum shear. |

## Reproduce the calculations

Run in a writable copy. The reference run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9. ReportLab is required only to regenerate the three figures. Use pdfLaTeX with Mathpazo and the packages listed in [shear.tex](shear.tex).

~~~
OPENBLAS_NUM_THREADS=1 python3 -B check_shear.py
OPENBLAS_NUM_THREADS=1 python3 -B check_shear.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error shear.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error shear.tex
~~~

The first command runs [the checks](check_shear.py) and writes ten CSV files. The second repeats them and calls [the figure generator](figures.py) for [the rotation orbit](orbit.pdf), [the stress kernels](signs.pdf) and [the resolvent](poles.pdf). Compare the output with [checks.txt](checks.txt). The program raises an exception on a failed test. Allow for roundoff in the tables. The continuum arguments and replication limits are analytic.

## Read the data

Entropy and relative entropy are in nats. The finite experiments use the conditional state on the selected arrow block. The cost of selecting the block and a microscopic implementation of the continuous model remain open.

| Data | Calculation |
| --- | --- |
| [arrows.csv](arrows.csv) | Integrate the Kubo–Mori matrices for the arrow products and a separate screen basis by 32-node quadrature for $q=3/2,2,3,5,11$. |
| [orbit.csv](orbit.csv) | Rotate the even subspace through 121 angles at each of three labels. Compare energy, mutual information and negativity. |
| [collective.csv](collective.csv) | Use matrix logarithms to check the exact relative entropy identity for 144 seeded random unitary preparations on one to three pairs. |
| [parity.csv](parity.csv) | Compare a controlled rotation with the minimum at the same coherence through 64 pairs. Direct matrix tests go through four pairs. |
| [signed.csv](signed.csv) | Form 256 commutator matrices on eight axes using four labels, four weights and 16 phases. Each row summarizes one phase sweep. The two sorted singular values at one frequency distinguish the weights. The parallel and orthogonal columns sample the sine maximum. |
| [cuts.csv](cuts.csv) | Compare mixed losses and conditional mutual information for 100 four-qubit states. |
| [edges.csv](edges.csv) | Match classical and isotropic two-qubit states entry by entry in four circulant kernels on 16 directions. Each table is specified by its first row. |
| [transport.csv](transport.csv) | Check the energy bounds through angular weight eight for 20 positive jump forms on seven rings with 96 angles each. |
| [free.csv](free.csv) | Integrate 20 disk intersection probabilities. A separate check uses 80,000 samples of a pair of momenta. |
| [poles.csv](poles.csv) | Evaluate the scaled resolvent at 81 points for each of three radial profiles and three coupling ratios. Compare with direct 90-node matrix solves for $z\ge0.01$ and check the limiting overlaps independently. |
