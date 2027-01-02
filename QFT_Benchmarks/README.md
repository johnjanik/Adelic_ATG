# QFT benchmarks

[Adelic ATG](../README.md) · [Benchmark roadmap and references](../Black_Hole_Information/QFT_BENCHMARKS.md) · [Arithmetic fluctuation representation](../atg/emergence/README.md)

The roadmap orders the first eleven tests by the amount of new theory and computation they need. Study 12 follows the question of dimension raised by the chiral current series. Each folder holds one study. Comparisons 02 and 06 separate the model calculations into subfolders so a reference calculation can be checked independently.

| Study | Quantity to predict |
| --- | --- |
| [01 · Free chiral current](01-chiral-current/README.md) | Energy profile from relative entropy at moving cuts |
| [02 · Critical chains](02-critical-chains/README.md) · [Ising](02-critical-chains/ising/README.md) · [XX](02-critical-chains/xx/README.md) | Block purity and sensitivity to a phase on one copy |
| [03 · Rindler detector](03-rindler/README.md) | Excitation and de-excitation spectra |
| [04 · Many currents](04-many-currents/README.md) | Effective channel count from stress and thermal flux |
| [05 · Klein–Gordon field](05-klein-gordon/README.md) | Timelike response from two null translations |
| [06 · Disjoint intervals](06-disjoint-intervals/README.md) · [Fermion](06-disjoint-intervals/fermion/README.md) · [Current](06-disjoint-intervals/current/README.md) | Modular transport between separated intervals |
| [07 · Moving mirror](07-moving-mirror/README.md) | Energy flux around a radiation entropy maximum |
| [08 · Schwinger model](08-schwinger/README.md) | Neutral mass and gauge-invariant correlations |
| [09 · Transverse scalar field](09-transverse-scalar/README.md) | Separation and enclosing radius of two packets |
| [10 · Sinh-Gordon theory](10-sinh-gordon/README.md) | Scattering phase and three-particle factorization |
| [11 · JT gravity with a bath](11-jt-bath/README.md) | Radiation entropy and information recovery during evaporation |
| [12 · Weyl doublet](12-weyl-doublet/README.md) | Rank, charge and low-energy mode count of the observed modular generator |

## Reading the results

[01 · Chiral current](01-chiral-current/chiral-current.pdf) passed its held-out profile test at 0.383% weighted absolute error. A [fixed-budget follow-up](01-chiral-current/budget/README.md) passed in 320 of 320 simulated reconstructions with 0.611% median error. It supplies the vacuum calibration separately. Studies 02 through 11 describe proposed tests. Their target formulas come from the reference theories.

The [chiral entropy study](01-chiral-current/entropy/README.md) treats mixed sources and pure perturbations with signed stress. It gives a conditional prediction for the change of geometric entropy between two cuts.

The [nested entropy study](01-chiral-current/second-law/README.md) recovers the modular correction by forgetting where a signal was placed among reference copies. The resulting entropy gain is nonnegative. An independent physical area response remains open.

The [boundary study](01-chiral-current/boundary/README.md) tests what relativistic field axioms fix, constructs a shared entropy readout and recovers the arithmetic transverse fractions with signed uniform probes.

The [overlapping cuts study](01-chiral-current/overlaps/README.md) proves a three-cut factorization and separates modular consistency from entropy calibration. It also tests a continuous binary record in the original arithmetic corner.

The [refinement study](01-chiral-current/refinement/README.md) tests whether arithmetic tensor comparison selects the boundary entropy. It gives an exact criterion for relative multiplicities and a growing construction with the original product reference.

The [matched-pair study](01-chiral-current/matched-pairs/README.md) tests the arithmetic pulse at fixed resolution and derives the entropy response under a connected modular resonance condition. A binary feedback experiment reaches the limiting response while keeping every occupation sector.

The [autonomous alignment study](01-chiral-current/autonomous-alignment/README.md) derives two kinetic thresholds and an information lower bound for retaining the first record. It tests the sign bias of the original pulsed pairs and a separate coherent preparation.

The [replenishment study](01-chiral-current/replenishment/README.md) derives neutral coherence from a shared trace arm and proves its relaxation under repeated arithmetic encounters. It accounts for the entropy of the entire emitted stream and determines the information rate with collective control.

The [stationary flux study](01-chiral-current/flux/README.md) compares modular time with scale crossings. It tests a trace sampling rule against the quantum doubling arrow and constructs stationary streams with the same proper marginals and opposite neutral signals.

The [three-record study](01-chiral-current/three-record/README.md) proves an equilibrium extension theorem for overlapping regions and gives a joint modular measurement of the sign. A driven model creates the correlation while preserving every observed pair state.

The [marked interaction study](01-chiral-current/marked-transfer/README.md) derives polarization and a transfer to order from overlapping original pulses. It proves a logarithmic information bound at unrestricted real depth and shows how unbounded denominators change the conclusion.

The [closed valuation study](01-chiral-current/valuation-flow/README.md) derives a stationary quantum limit and finite three-arm entanglement tests for the full pulse. All prime totals are conserved, compact detectors lose the signal, and the information available to new outputs grows sublinearly in total pulse strength.

The [relational frame study](01-chiral-current/relational-frame/README.md) constructs a finite cyclic readout that retains a stationary Bell witness. It derives a positive configuration energy and an obstruction to exchange of separate semibounded arm energies.

The [regional current study](01-chiral-current/regional-current/README.md) finds stationary circulation and a surviving Bell witness on a moving difference of arithmetic depths. It bounds long jumps and distinguishes the reference modular inclusions from those of the observed state.

The [long-wavelength study](01-chiral-current/long-wave/README.md) proves effective locality and measures transport under the closed pulse. It distinguishes the sharp arithmetic front from the ellipsoid obtained by rescaling low-energy velocities.

The [Weyl doublet study](12-weyl-doublet/README.md) derives eight transverse crossings per section in a specified eight-arm preparation. Retaining an additional path preserves a constant gap. Two observations omitting different paths share at most two linear directions in their common transfer algebra.

The [common cone study](12-weyl-doublet/common-cone/README.md) proves a gap when two probes omit different paths. It constructs a wave using a permutation-symmetric residue rule and tests chirality, velocity and calibrated Dirac energy separately.

For each run record the input state, available operations, calibration data and withheld prediction. Compare the arithmetic answer with an independent reference and a control that could fail. Report arithmetic resolution, physical regulator, measurement precision and preparation cost separately. Keep the code, checks, results and reproduction instructions in the relevant study folder.
