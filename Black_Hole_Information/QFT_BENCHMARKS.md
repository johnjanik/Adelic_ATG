# Which quantum field theories can test Adelic ATG?

[Browse all model folders](../QFT_Benchmarks/README.md)

The first eleven problems are ordered by the amount of new physics and computation needed to get a meaningful answer. The twelfth grew out of the first study. The first two are the best starting pair. The sixth is the strongest test of what the modular observations actually identify.

| Problems | What we already have | What the test adds |
| --- | --- | --- |
| 1–4 | Current pulses, finite replica operations, modular spectra and stress fluctuations | Independent energy, purity, detector and thermal measurements |
| 5–7 | Candidate null translations, interval algebras and relative entropy | A competing field realization, disjoint regions or an imposed radiating boundary |
| 8–11 | Correlation tests, information bounds and recovery criteria | A gauge theory, transverse spacetime, scattering theory or dynamical gravity |

The starting point is the [selected continuous fluctuation representation](../atg/emergence/README.md), where one normalized channel realizes a chiral current on a light ray. The finite arithmetic clock alone is recurrent. Recovering a familiar property after choosing the current representation checks the construction. To make a prediction from arithmetic, fix the observable map, resource limits and time convention before examining the quantity being tested.

## I. Start with calculations we can check independently

### 1. [Free chiral U(1) current](../QFT_Benchmarks/01-chiral-current/README.md) — can we read the energy profile from moving cuts?

**First result** · The [blind numerical study](../QFT_Benchmarks/01-chiral-current/chiral-current.pdf) recovered the asymmetric energy profile with 0.383% weighted absolute error in the selected representation. The [controls](../QFT_Benchmarks/01-chiral-current/README.md) quantify the preparation and resolution limitations.

**Fixed budget** · The [second study](../QFT_Benchmarks/01-chiral-current/budget/README.md) used two finite counts per frequency and a computed vacuum. Across 20 fresh pulses all 320 simulated reconstructions passed with median error 0.611%. An [allowed loss of phase](../QFT_Benchmarks/01-chiral-current/budget/PHASE.md) defeats uniform recovery even in that family. Learning the vacuum within the record budget remains open.

The [existing null-interval calculation](null-bound/README.md) gives two regression values. At unit energy in $(0,1)$ the polynomial pulse gives $\pi/3$ nats of interval relative entropy and the sine pulse gives $\pi/3+133/(144\pi)$. Reserve a third, asymmetric pulse as a blind test.

For a coherent pulse, the relative entropy $D(a)$ on the **right half-line** should satisfy $D''(a)=2\pi\,\mathcal E(a)$, where $\mathcal E$ is its null energy density. Estimate the left side from arithmetic correlations at successive cutoffs. Compare with energy calculated independently from the profile. Differentiating the continuum formula used to generate the data would be circular.

**Control.** Forget a fair random sign on the pulse. The energy stays the same while the leading quadratic term of the relative entropy disappears at a fixed cut. This [known distinction](modular-response/README.md) tests any proposal to use distinguishability alone as the source of gravity. See [Bostelmann, Cadamuro and Del Vecchio](https://arxiv.org/abs/2012.14401).

**Entropy correction** · The [third study](../QFT_Benchmarks/01-chiral-current/entropy/README.md) shows how to recover the missing energy from the entropy change in the sign control. It also gives a conditional test of geometric entropy for signed perturbations. Deriving the physical area response remains open.

**Nested cuts** · The [fourth study](../QFT_Benchmarks/01-chiral-current/second-law/README.md) derives an entropy law by comparing replicated states on nested algebras. A proposed physical correction must respond even when every intervening matter observable has its vacuum statistics.

**Boundary entropy** · The [fifth study](../QFT_Benchmarks/01-chiral-current/boundary/README.md) gives a shared arithmetic readout of modular compensation. The vacuum field axioms allow an empty sharp boundary algebra. Uniform signed perturbations recover a transverse measure. The physical metric and gravitational response remain open.

**Overlapping cuts** · The [sixth study](../QFT_Benchmarks/01-chiral-current/overlaps/README.md) constructs partner-independent records and tests what fixes their entropy response. The original arithmetic reference imposes a quantitative obstruction on finite-copy readout.

**Growing records** · The [seventh study](../QFT_Benchmarks/01-chiral-current/refinement/README.md) constructs compatible boundary states in growing arithmetic factors. A specific comparison of pairs with matching labels would fix the entropy response. Ordinary tensor comparison leaves this operation open.

**Microscopic pairs** · The [eighth study](../QFT_Benchmarks/01-chiral-current/matched-pairs/README.md) gives a finite obstruction to reversible comparison and a conditional resonance criterion. A separate controller on two independent banks recovers the binary entropy response asymptotically.

**Autonomous alignment** · The [ninth study](../QFT_Benchmarks/01-chiral-current/autonomous-alignment/README.md) separates measurements of entropy from complete microscopic agreement. Its time-independent process requires a source of directional bias. A closed apparatus at the joint reference cannot supply one.

**Reservoir and direction** · The [tenth study](../QFT_Benchmarks/01-chiral-current/replenishment/README.md) derives a neutral preference from two original interactions sharing a trace arm. It proves that reuse with equilibrium partners exhausts the supply, and bounds the number of independent preparations needed for alignment.

**Stationary information flux** · The [eleventh study](../QFT_Benchmarks/01-chiral-current/flux/README.md) separates geometric crossings from usable information. A stationary correlation can sustain the pulse with one shared arm, and full local modular invariance rules out that correlation.

**Overlapping modular inclusions** · The [twelfth study](../QFT_Benchmarks/01-chiral-current/three-record/README.md) separates the unique modularly invariant extension from correlations sharing all its proper marginals. It derives a signed clock test and solves a stationary model powered by fresh polarized spins.

**Marked interactions and renewal** · The [thirteenth study](../QFT_Benchmarks/01-chiral-current/marked-transfer/README.md) tests a signed square phase, a two-qubit modular response and a three-mark contact. A stationary output in the ambient extension requires drift at a finite place in this model.

**Closed valuation dynamics** · The [fourteenth study](../QFT_Benchmarks/01-chiral-current/valuation-flow/README.md) keeps a fixed set of full arms. A noncommuting valuation readout retains three-party entanglement while the position distribution spreads. The study also bounds the cost of replenishing distinct outputs.

**Relational measurements and energy** · The [fifteenth study](../QFT_Benchmarks/01-chiral-current/relational-frame/README.md) follows the pulse with a finite denominator record while retaining entanglement. It proves preservation of the limiting pulse energy law under this readout and tests where positive energy can be localized.

**Energy exchange between moving regions** · The [sixteenth study](../QFT_Benchmarks/01-chiral-current/regional-current/README.md) proves positive energy circulation with a finite frame reading on the same stationary state that supports Bell reconstruction. It tests unwrapped transport, the two modular clocks and the obstruction to exact bounded support.

**Long wavelengths and the arithmetic cone** · The [seventeenth study](../QFT_Benchmarks/01-chiral-current/long-wave/README.md) finds a local transport law and a finite pulse speed. It proves that the low-energy speeds vanish and tests which additional dynamics would turn the limiting quadratic form into a wave cone.

### 2. [Critical Ising and XX chains](../QFT_Benchmarks/02-critical-chains/README.md) — can the replicas actually compare quantum states?

Use these spin chains as lattice regulators for the Majorana and Dirac conformal field theories. Take the XX chain at half filling. Compare the [arithmetic replica operations](../atg/replicas/README.md) with an independent calculation from the spin ground state. For a single contiguous block $A$ of length $L$ in a large periodic chain of length $N$, the exact quantum swap between two independent copies has expectation $P(L)=\mathrm{Tr}\,\rho_A^2$. In the ground-state scaling regime $1\ll L\ll N$,

$$
\frac{P(2L)}{P(L)}\longrightarrow 2^{-c/4}.
$$

The target is $2^{-1/8}$ for critical Ising and $2^{-1/4}$ for XX. The ratio removes the unknown multiplicative constant. Check the individual finite-size values as well.

**Decisive control.** Apply a unitary $U$ diagonal in the measured position basis to just one block. Choose it so $[U,\rho_A]\ne0$. The position histogram stays fixed. The coherent comparison changes by

$$
P(L)-\mathrm{Tr}(\rho_A U\rho_A U^\dagger)=\tfrac12\|[\rho_A,U]\|_{\rm HS}^2.
$$

Compare the phase-sensitive answer with classical agreement of two position records, $\sum_s p_s^2$. Use the full block swap only as a reference. Specify how blocks map to arithmetic records and which [matched operations](coherent-cuts/README.md) the test implementation actually uses. Any extra phase control or swap must be charged separately. See [Hastings et al.](https://arxiv.org/abs/1001.2335), [Calabrese and Cardy](https://arxiv.org/abs/0905.4013) and [Peschel and Eisler](https://arxiv.org/abs/0906.1663).

### 3. [The Rindler vacuum](../QFT_Benchmarks/03-rindler/README.md) — does an independent detector see the Unruh ratio?

Couple a two-level detector to a smeared current along a boost orbit. Use the [ordered arithmetic spectra](../atg/emergence/emergence.py) to estimate excitation and de-excitation at several detector gaps $\omega>0$. For dimensionless boost rapidity, the long-time rate ratio is $e^{-2\pi\omega}$. With an independently supplied proper acceleration $a$, the proper-time formula is $e^{-2\pi\omega/a}$ in natural units.

**Failure test.** Hold switching duration and gap fixed while increasing arithmetic resolution, then increase duration. Track recurrences and repeat with the order reversed. Detailed balance built into the modular state is a useful normalization check. It cannot calibrate proper acceleration by itself. See the [Unruh review](https://arxiv.org/abs/0710.5373).

### 4. [Many free currents](../QFT_Benchmarks/04-many-currents/README.md) — does finer arithmetic precision create more matter?

At modulus $d$, the [stress calculation](spin-two/README.md) counts $N_d=d^2\prod_{p\mid d}(1-p^{-2})$ normalized residue channels. Equal action of the translation generator on every channel gives stress fluctuations proportional to $N_d$ and obstructs a finite local stress in that limit.

Compare the stress coefficient with an independent [thermal flux measurement](https://arxiv.org/abs/1202.0239). A right-moving conformal channel at temperature $T$ carries excess flux $\pi cT^2/12$ in natural units, with $c=1$ per free current. Specify both the heated modes and the modes the detector sees. Hold the physical preparation and detector bandwidth fixed across refinements, then compare with heating every resolved mode.

**Failure test.** If the two inferred values of $c$ disagree for the same modes, or both diverge for a purported fixed matter theory, we have found a problem with the interpretation of residue refinement. An imposed channel cutoff would have to be reported.

## II. Test what geometry the correlations distinguish

### 5. [Massive Klein–Gordon field in 1+1 dimensions](../QFT_Benchmarks/05-klein-gordon/README.md) — do the two clocks describe one field?

Compare the [reciprocal translation](paired-cuts/README.md) $P_+=p,\ P_-=\kappa/p$ on one particle with two independent chiral currents. In the former model $m^2=4P_+P_-=4\kappa$. The scalar retarded kernel strictly inside the future cone is $\tfrac12J_0(m\sqrt{t^2-x^2})$ and it vanishes outside the cone.

Fix the scale from one measurement. Predict the signs and zeros of the response at other separations, using the same source and receiver smearing in theory and data. For derivative currents compare the corresponding derivatives of the kernel. The [existing Bessel calculation](null-writes/README.md) supplies a check. The challenge is to recover the response from the measured probes while withholding the second dispersion relation.

### 6. [Two disjoint intervals](../QFT_Benchmarks/06-disjoint-intervals/README.md) — can we identify the observable algebra?

Use a complex chiral fermion and the chiral U(1) current it generates. Both have chiral central charge one and geometric vacuum modular flow on one interval. Their modular flows on a union of two intervals differ sharply.

* The [free fermion field](https://arxiv.org/abs/0903.5284) mixes a finite set of trajectories, one per interval.
* The [additive current algebra](https://arxiv.org/abs/1809.00026) has a nonlocal integral kernel. Its two-interval mutual information is also known.

Give the reconstruction only single-interval calibration and the specified joint measurements. Vary the interval separation and compare the predicted modular transport of a localized packet and mutual information with both exact solutions. Keep the fermionic field algebra, its even observables and the current algebra distinct. A test restricted to common observables may leave the extension unidentified.

**Why this matters.** This is a known QFT example of the ambiguity behind the [hidden arithmetic phase](coherent-cuts/README.md). It can expose missing coherent observations even when every one-interval check passes.

### 7. [A moving mirror in 1+1 dimensions](../QFT_Benchmarks/07-moving-mirror/README.md) — can one state account for radiation and entropy?

Prescribe a smooth, asymptotically inertial reflecting trajectory with a long radiating interval. Use a free conformal field and a fixed incoming vacuum. Independently reconstruct the outgoing stress flux $F(u)$ from current correlations and the vacuum-subtracted radiation entropy $S(u)$ up to retarded time $u$ from the outgoing state. For the [Bianchi–Smerlak setting](https://arxiv.org/abs/1404.0602), in natural units and nats,

$$
2\pi F(u)=S''(u)+\frac{6}{c}S'(u)^2 .
$$

A smooth nondegenerate entropy maximum must therefore have negative flux there. A test that derives both curves from this equation has no independent check. The supplied mirror motion plays the role of the background. It supplies no gravitational dynamics or horizon area.

## III. Add one major ingredient at a time

### 8. [Massless Schwinger model](../QFT_Benchmarks/08-schwinger/README.md) — can a gauge constraint make a coherent comparison physical?

In one-flavor massless QED in 1+1 dimensions, Gauss’s law constrains charge and the physical boson has mass $m=e/\sqrt{\pi}$ in the conventional normalization. Use an independently fixed gauge coupling $e$. Compare electric-field correlations with the [known spectrum](https://arxiv.org/abs/1305.3765). Test the difference between a bare charged field and a neutral pair joined by a gauge transporter.

This requires a gauge-invariant observable algebra, a choice of boundary flux data and a generator satisfying Gauss’s law. Check whether the [arithmetic exchange](coherent-cuts/README.md) reproduces the neutral correlation without reading a forbidden endpoint. The arithmetic phase ambiguity by itself establishes no gauge law.

### 9. [Free scalar field in 3+1 dimensions](../QFT_Benchmarks/09-transverse-scalar/README.md) — can we recover transverse distance?

Prepare two equal-energy packets with adjustable transverse separation. The [existing scalar examples](paired-cuts/README.md) keep longitudinal clocks unchanged while changing the enclosing radius. Now give the arithmetic receiver access to a specified family of transversely varying null cuts. Compare the relative entropy of shifted packets with the [free-field null-plane result](https://arxiv.org/abs/2107.00039).

Calibrate one transverse ruler, withhold several offsets and rotations, and ask how well the inferred distance predicts the energy–radius product. Distinguish the test with assigned Euclidean coordinates from reconstruction using only residue channels. This is the most direct check on the missing spatial radius in the [physical Bekenstein comparison](null-bound/README.md).

### 10. [Sinh-Gordon theory](../QFT_Benchmarks/10-sinh-gordon/README.md) — can the construction reproduce genuine scattering?

Use the exact factorized scattering theory in 1+1 dimensions as the reference. Fix the mass and a single coupling convention. Prepare two separated incoming wave packets and infer the elastic phase shift over a range of relative rapidities. Check a third packet for factorization, including the absence of particle production.

The present Gaussian fluctuations give a free baseline. A nontrivial phase requires interacting dynamics or a deformation of the local algebras. A [construction starting from a prescribed scattering matrix](https://arxiv.org/abs/math-ph/0601022) provides a useful control. An arithmetic prediction would have to obtain the phase independently.

### 11. [Jackiw–Teitelboim gravity coupled to a bath](../QFT_Benchmarks/11-jt-bath/README.md) — can the records track a Page transition?

This final problem adds dynamical gravity to QFT. Choose a specified evaporating model with a non-gravitating bath. Supply the gravitational action, dilaton normalization, bath coupling and initial state. Compare the time dependence of the radiation entropy and the recovery of an interior perturbation by an exterior observer with the [island calculation](https://arxiv.org/abs/1911.12333).

The entropy of a field state, information accessible to a receiver and the generalized entropy of a gravitational region are different quantities. Report each separately. Agreement in this model would test the information machinery with given gravitational inputs. Deriving Newton’s constant and the four-dimensional area coefficient would remain separate tasks.

## IV. Follow the low-energy geometry of the arithmetic pulse

### 12. [Weyl doublet](../QFT_Benchmarks/12-weyl-doublet/README.md) — can modular dynamics generate three propagation directions?

Keep the original arithmetic coefficients and compare the observed spectra before and after omitting a transfer path. The [calculation](../QFT_Benchmarks/12-weyl-doublet/weyl-doublet.pdf) predicts the pulse threshold, transverse node count and cubic low-energy weight of a particular observation. The full transfer algebra retains a fixed gap. An additional arithmetic address turns the relative doublet into an ordinary modular transition. Test whether independent observers can identify the same translations without first specifying which arm they both omit.

The [two-probe study](../QFT_Benchmarks/12-weyl-doublet/common-cone/README.md) finds a uniform gap for different omissions and a symmetric alternative using an arithmetic residue. Opposite residue choices produce the same leading kinetic form but lose the shared transition. A further test is whether the matter interaction itself selects a common residue and an additive momentum frame.

## What to record for every run

1. Fix the state, accessible algebra and clock. List every external control, including a replica swap, acceleration, cut separation or coupling.
2. Reserve a prediction before fitting any scale. Report agreement with an independent QFT calculation and the result on a control designed to fail.
3. Vary the arithmetic height, number of replicas, field regulator and measurement time separately. Track the error, contrast and cost on the original preparations. Distinguish a mathematical operation available in the algebra from an implemented arithmetic operation.
4. State whether the result checks an existing formula, tests a chosen realization or selects a physical structure from the arithmetic data.

The practical sequence is **1 → 2 → 6** for modular reconstruction, **1 → 3 → 7** for horizon radiation, and **4 → 5 → 9** for the stress tensor and spatial radius. The remaining models require more input.
