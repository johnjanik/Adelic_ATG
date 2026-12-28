# Foundations

[Adelic ATG](../README.md) · [Notes 1–54](../atg/README.md) · [Black_Hole_Information](../Black_Hole_Information/README.md)

**What can we learn about an arithmetic space by measuring it one prime at a time?**

[Arithmetic Tensor Geometry](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026) (ATG) asks when many copies of one tensor can be converted into another by local linear maps with controlled arithmetic cost and approximation error. Each local map acts at one specified tensor site.

**Adelic ATG** uses that comparison to study the noncommutative geometry of the **adèle class space**. Our goal is to determine which distances, spectra and relations between primes follow from arithmetic alone. When several models fit the same data, we look for a measurement that distinguishes them.

[Guide to all 54 research notes](../atg/README.md) · [Run the first experiment](#a-three-prime-experiment) · [Modular time and locality](#from-modular-time-to-locality) · [Prime locality](#the-open-question)

## A three-prime experiment

Two Dirac operators in [Note 7](../atg/correlations/atg-correlations.pdf) have the same spectrum, including multiplicities, and give the same distances between points. To probe their topology, choose a residue class and pair a loop supported over it with each operator. The resulting integer is a *winding index*. The two operators agree on **every such test involving one or two primes**.

Now test the residue 1 modulo 105. This asks for 1 at **3, 5 and 7 simultaneously**. The first operator gives **6** and the second gives **10**.

The extra term is four times a product of three factors. Each factor is +1 at residue 1, −1 at residue −1 and zero elsewhere. Summing over any one coordinate cancels the term. No increase in the precision of the other two can reveal it.

Run the two calculations from the repository root with Python 3.10 or later. They use only the standard library.

```sh
python3 atg/correlations/correlations.py 105 1
python3 atg/correlations/correlations.py 105 1 \
  --contrast 3 1 -1 --contrast 5 1 -1 --contrast 7 1 -1
```

You can also open the [interactive table](../atg/correlations/prime-correlations.html) locally. Choose **3 × 5 × 7**, add one extra copy, check **Show change only**, then select **Sum all six** at 7. The entire table becomes zero.

## From Dynkin mutations to adèles

[Wildberger’s mutation game](https://doi.org/10.1142/S1005386720000061) led us to ask how far a reflection moves a weight. In the [seven-dimensional representation of split G₂](../atg/atg-lie.pdf), the integers controlling a mutation give the exponents of a diagonal matrix. For the long coroot, shifting the exponents to start at zero gives $M(x)=\operatorname{diag}(I_2,xI_3,x^2I_2)$. We can now compute the cost of the same matrix over the reals and at each prime.

An adèle collects a real coordinate and a $p$-adic coordinate for each prime, integral at almost every prime. The adèle class space identifies points related by multiplication by a nonzero rational. The identity $M(qx)=M(q)M(x)$ lets us track this scaling even when some coordinates vanish. We keep the arrows $x\mapsto qx$ through the crossed product

$$
C_0(\mathbb A_{\mathbb Q})\rtimes_r\mathbb Q^\times.
$$

Here $q$ acts at every prime at once. On this algebra we build operators that measure differences in the adèle coordinates themselves, even between points on the same rational orbit. We call this the *transverse distance*.

```mermaid
flowchart TD
    G["Dynkin mutations<br/>Seven weights of G₂"]
    T["Tensor comparison<br/>Local arithmetic costs"]
    G --> A["Adèle class space<br/>Rational dilations"]
    T --> A
    A --> S["Spectral geometry<br/>Distance and winding"]
    A --> M["Measured geometry<br/>Trace and modular time"]
    S --> W["Joint winding indices<br/>Can pairs miss a signal?"]
    M --> R["Relative entropy<br/>What survives averaging?"]
    W --> P["Locality across primes<br/>Test the full reversible map"]
    R --> P
    S --> D["Calibrated Dirac symmetries<br/>Which clocks and heights survive?"]
    D --> P
    M --> C["Fluctuations of rational arrows<br/>A local net on a line"]
    C --> T2["Rational transport<br/>Which profiles move continuously?"]
    T2 --> M2["Marked products<br/>A distinguished modular orbit"]
    M2 --> E2["Dirac energy and prime shifts<br/>Measure phase by interference"]
    D --> E2
    E2 --> B2["Paired measurements<br/>Cancel common phases"]
    M --> B2
    B2 --> F2["Replica consistency<br/>A fixed law or a batch decision"]
    F2 --> L2["Local preparations<br/>Test a third replica"]
    C --> L2
    L2 --> A45["Field attenuation<br/>Measure the arithmetic height"]
    P --> A45
    A45 --> C46["Coherence at one prime<br/>Test signed responses and returns"]
    C46 --> R47["Finite records<br/>Verify an identity branch"]
    R47 --> P48["Reversible pointers<br/>Find the common fixed space"]
    P48 --> J49["Shared pointer<br/>Test opposite steps"]
    J49 --> S50["Independent data sites<br/>Count the shared pointer"]
    S50 --> T51["Modular sufficiency<br/>Transport the four-arm clock test"]
    T51 --> U52["Modular clocks<br/>Compare two position readings"]
    U52 --> V53["Position phase cost<br/>One sign tests the full preparation"]
    V53 --> W54["Unchanged arithmetic records<br/>Recover a shared sign"]
    W54 --> O["What makes the same sign<br/>persist across trials?"]
    classDef focus fill:#e2f4ef,stroke:#117367,color:#0d423d
    classDef source fill:#f1f5fb,stroke:#68829c,color:#19344d
    classDef question fill:#fff4e9,stroke:#b36138,color:#6c3215
    class G,T,S,M source
    class A,P,D,C,M2,E2,B2,F2,L2,A45,C46,R47,P48,J49,S50,T51,U52,V53,W54 focus
    class W,R,O,T2 question
```

## Research goals and reading paths

| Notes | Goal | Where to start |
| --- | --- | --- |
| 1–6 | Recover a transverse distance that sees changes in local units. Construct a Fourier self-dual Dirac operator after stabilization. Test its orientation under real reflection and its winding index away from zero. | [Seven weights of G₂](../atg/atg-lie.pdf) · [Transverse distance](../atg/transverse/atg-transverse.pdf) · [Rational orientation](../atg/diagonal/atg-diagonal.pdf) |
| 7–15 | Determine how much joint winding, ground-state multiplicity and spectral growth the local data fix. | [Prime correlations](../atg/correlations/README.md) · [Ground spaces](../atg/reconstruction/README.md) · [Energy calibration](../atg/calibration/README.md) |
| 16–18 | Relate the marked Bost–Connes system to the adelic K-homology class. Identify the extra operator data needed to recover the metric and energy levels. | [Connes–Thom comparison](../atg/thom/README.md) · [Unbounded Kasparov product](../atg/unbounded/README.md) |
| 19–20 | Equip a finite corner of the Haar crossed product with a trace that measures dimension and a faithful arithmetic state that determines Tomita–Takesaki modular time. | [The type II₁ factor](../atg/modular/README.md) · [Measured distance](../atg/measured/README.md) |
| 21–24 | Use relative entropy to test tensor comparison and determine which information a conditional expectation preserves. | [Entropy tests](../atg/entropy/README.md) · [Modular sufficiency](../atg/sufficiency/README.md) |
| 25–28 | Determine when averaging preserves the original residue information and the rings generated by Haar probabilities. Test locality before and after averaging. | [Residue fields](../atg/residues/README.md) · [Haar probabilities](../atg/haar/README.md) · [Arithmetic dilation](../atg/dilation/README.md) |
| 29 | Determine when modular time forces locality of a reversible map on the data and Haar seeds. | [The full reversible graph](../atg/graph/README.md) |
| 30 | Recover the finite precision of auxiliary systems and test its preservation by changing the common origin of two inputs. | [Auxiliary precision](../atg/filtration/README.md) |
| 31 | Test whether Fourier symmetry forces common translation invariance and determine which rational windows recover every finite comparison. | [Fourier duality](../atg/duality/README.md) |
| 32 | Recover rational position windows from phase independence of output probabilities, while leaving arrows free to change. | [Rational windows](../atg/windows/README.md) |
| 33 | Separate the cost of comparing amplitudes from the cost of reading a phase in averaged arithmetic probabilities. | [Phase independence](../atg/phase/README.md) |
| 34 | Determine when replicated inclusions force independent arithmetic measurements and test the answer with two pairs. | [Measurements on replicas](../atg/replicas/README.md) |
| 35 | Identify the states that position would need to recover and compute the cost and optimal error of simulating a paired measurement. | [Modular sufficiency](../atg/recovery/README.md) |
| 36 | Recover modular stability from coarse real clocks and a single class-space height band while allowing the dilation arrows to change. | [Arithmetic conditioning](../atg/conditioning/README.md) |
| 37 | Classify exact symmetries of the replicated calibrated energy and determine which preserve the real clocks and the full height. | [Dirac symmetries](../atg/symmetry/README.md) |
| 38 | Construct a local net from arithmetic fluctuations. Test whether the modular time of the original state can survive in a representation with proper half-sided inclusions. | [Modular time and locality](../atg/emergence/README.md) |
| 39 | Determine when rational permutations give continuous translations in the limit. Recover the continuous subspace and measure the cost of averaging across prime labels. | [Rational transport](../atg/transport/README.md) |
| 40 | Recover the phase of each rational shift from multiplication. Construct a continuous representation and test when arithmetic fluctuations realize it. | [Marked multiplication](../atg/marking/README.md) |
| 41 | Compute how much of a packet survives at a given Dirac commutator cost. Test whether the spectrum selects its phases and measure the missing correlations. | [Dirac energy and prime shifts](../atg/variation/README.md) |
| 42 | Cancel common phases by measuring the same observable twice. Determine when the original clock fixes the readout and test the effect of incomplete source calibration. | [Preparing arithmetic observables](../atg/preparation/README.md) |
| 43 | Determine when replica symmetry forces positive pair coefficients. Compare two decisions on the same records and compute sharp bounds under both reference states. | [Do replicas select autocorrelation?](../atg/autocorrelation/README.md) |
| 44 | Compare locality within an interval with consistency across replicas. Determine how much of a calibrated field must survive to guarantee an extension of a phase average. | [Locality and compatible preparations](../atg/compatibility/README.md) |
| 45 | Compute the arithmetic cost of transmitting a fraction of the field. Test two operations with equal costs and different replica behavior. | [The arithmetic cost of field attenuation](../atg/amplitude/README.md) |
| 46 | Measure coherence loss at a prime from one fixed input preparation. Derive sharp finite bounds, combine them across primes and test compatibility even with positive responses. | [Measuring coherence loss at each prime](../atg/coherence/README.md) |
| 47 | Determine when a finite record certifies an identity branch. Compare adaptive output experiments with a verified pointer that bounds the mass of nearby phases. | [Can a finite record certify coherence?](../atg/records/README.md) |
| 48 | Find the largest identity projection in a reversible arithmetic pointer. Compare three implementations of one channel and test what survives at finite precision. | [Which pointer records certify coherence?](../atg/pointer/README.md) |
| 49 | Test cancellation on independent position records sharing a pointer. Use a conserved product of local units to separate modular balance from equality of phases. | [Do opposite arithmetic steps cancel?](../atg/cancellation/README.md) |
| 50 | Separate independent data from their shared pointer. Count the cost of returning its label and detect failed exchange with one stationary probe. | [Do independent records fix the tensor sites?](../atg/sites/README.md) |
| 51 | Determine which arithmetic experiment must survive pointer erasure. Test a single modular time and find a sharp identity threshold for commuting expectations. | [When can the shared pointer be forgotten?](../atg/forgetting/README.md) |
| 52 | Classify the positions on which both clocks must agree. Detect lost information through a modular correlation or repeated depth measurements. | [Do the two modular clocks agree?](../atg/clocks/README.md) |
| 53 | Apply a single binary position phase to four identical preparations. Test whether erasing the pointer preserves the phase cost and compute the rate with shared references. | [Who retains the cost of a position phase?](../atg/phase-cost/README.md) |
| 54 | Locate an unchanged reference inside the original arithmetic preparation. Classify the remaining binary ambiguity and bound the rate for one reused sign. | [Can a preparation supply its own reference?](../atg/reference/README.md) |

## From modular time to locality

One long-term goal is to determine whether spacetime can emerge from the adèle class space and ATG. A first test is whether the arithmetic state can give a family of local observable algebras with a nontrivial order.

[Note 38](../atg/emergence/atg-emergence.pdf) proves that no change of state inside the finite corner can give the required proper modular inclusion with a common cyclic and separating vector. But the same time parameter survives a limit of measurements on many copies. Collecting arrows into continuous profiles of their logarithmic ratios yields an ordered family of half-line algebras. Two modular groups then recover positive translations.

In the [recurrence experiment](../atg/emergence/emergence.html), fix the time at 24 and change the numerator limit from 3 to 192. A signal that nearly returns to its starting value now has about 1% of its original magnitude. Keeping each arrow separately gives a different limit with a recurrent clock.

[Note 39](../atg/transport/atg-transport.pdf) distinguishes shifting the limiting profile from multiplying the original rational labels. The latter loses overlap in the height windows of Note 38. Spreading the prime exponents over growing ranges allows exact rational multiplication to recover the desired translations. A reversible sign at three preserves the arithmetic state and costs zero ATG height, yet breaks this continuity.

The [transport experiment](../atg/transport/transport.html) compares these outcomes for the same rational shift. For any specified transport, two successive limits of arithmetic averages isolate its largest continuous subspace. That subspace can be zero.

[Note 40](../atg/marking/atg-marking.pdf) keeps each rational arrow as a specific operator. Its multiplication on normalized arrows has a positive weight. Removing this weight by polar decomposition fixes the shift and its phase. The modular orbit through the character that assigns every shift the value one gives a continuous representation. This orbit has zero spectral mass on the original arrow span.

The [marked multiplication experiment](../atg/marking/marking.html) shows how to realize this representation using a symmetric random walk on prime exponents. Positive square roots of the resulting probabilities give continuous transport in the limit. Giving some amplitudes a minus sign at three can destroy continuity while preserving all the probabilities and keeping the marked operators fixed.

[Note 41](../atg/variation/atg-variation.pdf) tests this sign in the calibrated Dirac geometry. The operator preserves each rational label. It measures height and leaves the energy distribution unchanged when signs in the packet change. Bounding the commutator uniformly rules out the continuous limit. A growing budget retains a calculable fraction, and the signs still matter.

In the [two-prime experiment](../atg/variation/variation.html), set the threshold at 0.20. The continuous sector carries about 49% of the limiting squared norm and the variation remains positive. A measurement comparing each packet to a fixed prime arrow detects the phase difference.

[Note 42](../atg/preparation/atg-preparation.pdf) measures the same self-adjoint observable on two copies. Simultaneous modular averaging retains only pairs of inverse arrows. Each coefficient becomes $|c_q|^2$, so any common phase cancels. Reading the surviving observable with the arithmetic state on the first copy and the trace on the second keeps the original clock. This readout is unique on the stationary algebra if the two positions are independent, the first has the arithmetic law and the paired arrows keep their modular frequencies.

In the [preparation experiment](../atg/preparation/prepare.html), switch the pointer phase between 0° and 180° at a mixing angle of 45°. The success probability stays fixed and the marked reading changes sign. The paired experiment cancels the sign. The source loss experiment shows why correcting the measured source probabilities matters even after all phases agree.

[Note 43](../atg/autocorrelation/atg-autocorrelation.pdf) distinguishes an observable chosen on two replicas from the marginal of a state on many replicas. Permutation symmetry alone permits negative marked coefficients. If the same pair state extends to arbitrarily many symmetric copies, its marked covariance is positive. On the finite scalar marked span this yields an autocorrelation. Requiring the prime exchanges and the stationary average on the very same two arms leaves only position terms.

In the [batch experiment](../atg/autocorrelation/correlate.html), choose four replicas and reverse the decision at three. The coefficient at two stays at $1/512$. The coefficient at three changes sign while the acceptance probability stays at one half. The centered pair signal is small, but either sign survives rescaling by the replica count.

[Note 44](../atg/compatibility/atg-compatibility.pdf) shows that a compatible preparation can retain a continuous sector. Another preparation gives the same limiting operation on the local fields and fails at the third replica. The difference is visible on odd powers of three, which carry vanishing weight in the limiting packets. Within the fixed averages of relative arithmetic phases, preserving a second half-line forces a constant response. Retaining at least half the calibrated field amplitude guarantees a compatible extension.

In the [replica experiment](../atg/compatibility/compatible.html), switch from a negative to a positive response at three. The continuous amplitude stays at one eighth. The negative choice would give a square with expectation $-1/8$ on three copies. The positive choice works at every size.

[Note 45](../atg/amplitude/atg-amplitude.pdf) shows why arithmetic comparison allows **less than half** to survive. A phase average at three transmits a quarter before rescaling. The exact linear map on the marked coefficients uses one direct copy and at most $2n$ bits of entry height on the $n$th tensor power. The [field experiment](../atg/amplitude/amplitude.html) compares this with a projection of height zero that gives the same mean and a different output norm.

When each prime is a separate tensor site, testing every product table forces the relative phase law to factor. Even then, two operations with the same arithmetic height and absolute multipliers can disagree on the third replica.

[Note 46](../atg/coherence/atg-coherence.pdf) recovers the loss at each prime by reading signed responses on successive powers. It is the supremum of the probability lost on an event that was certain before the operation. Finitely many responses usually give a lower bound on the loss. With independent primes and a certified lower bound on the total amplitude, measurements at other primes bound the loss from above as well.

In the [coherence experiment](../atg/coherence/coherence.html), four local readings and a total amplitude of $25/64$ certify that every prime transmits more than half. Remove the total calibration and the guarantee disappears. A separate test rules out 21 replicas for a law whose responses at every power are positive.

[Note 47](../atg/records/atg-records.pdf) identifies the largest identity branch that succeeds with the same probability on every input. A bit in the phase register can record this branch. If that register is discarded, even an adaptive sequence of finite output measurements cannot reliably certify positive identity weight over the full class. Nonzero phases can concentrate arbitrarily close to one.

In the [finite record experiment](../atg/records/records.html), the return on eight slots is about 0.994888 while the exact identity weight is only $1/1024$. A different preparation keeps one bit recording whether a controlled shift was idle. Its four initial amplitudes certify a weight of $1/2$ and bound the mass of nearby nonzero phases without assuming a gap.

[Note 48](../atg/pointer/atg-pointer.pdf) recovers the largest exact identity projection from one marked arrow and the reversible operation preserving the joint arithmetic state. For the original arithmetic pointer it is a position event. Its probability can vanish even when the reduced identity weight is close to one.

In the [pointer experiment](../atg/pointer/pointer.html), three reversible operations at two have the same reduced identity weight of $1/4$. One records the identity on a two-digit word. Another hides it even from the full pointer factor. The third has a measurable identity event of weight $1/4$ with no finite word certifying it.

[Note 49](../atg/cancellation/atg-cancellation.pdf) shows how two opposite steps can balance in modular time while their phases disagree. The product of the two local units within each record survives every reciprocal rational shift. A device can use this product to choose different phases on different orbits. If the shared average sends the bare opposite arrow to a scalar multiple of itself, that scalar must be one.

In the [shared pointer experiment](../atg/cancellation/cancellation.html), a three-bit pointer gives the same mean of $9/16$ whether shared or reset. Selecting records in the same arithmetic class raises the shared response to one while the reset response stays at $9/16$. The balanced tests also compare two devices that agree on every neutral data measurement and have different readable identity weights.

[Note 50](../atg/sites/atg-sites.pdf) distinguishes the two data sites at a single prime. A shared pointer gives both sites access to the same label. Producing the eight-class response from product data costs three extra ATG bits per trial. A fresh common word per trial supplies that rank exactly. Requiring the word back independent of the answer restores the three-bit cost.

In the [independent records experiment](../atg/sites/sites.html), exchange the backward records of two trials. Independent pointer draws change the product from one to $1/4$. One draw for all four records leaves it at one. The entropy experiment shows how little information the pointer can acquire while the extra ATG cost stays fixed.

[Note 51](../atg/forgetting/atg-forgetting.pdf) recovers the stationary test from four independent copies of the original arithmetic clock perturbation. Leaving any arm unperturbed removes the moving term. The original observations can remain sufficient while the transported test loses information. A single bounded reading of depth at one time of the transported modular flow detects that loss.

In the [modular sufficiency experiment](../atg/forgetting/forgetting.html), choose **Count pairs** and set the identity probability to 60%. If the phase law has no other atom and the ordinary and transported expectations commute on the tested balanced graphs, four opposite pairs force cancellation. Three still allow a counterexample. The precision experiment shows what changes when commutation is only approximate.

[Note 52](../atg/clocks/atg-clocks.pdf) shows that the joint and reduced clocks must agree on a position reading for every shared phase control exactly when the marked opposite steps leave the reading unchanged. Both clocks fix these positions. For the existing all-rational probes, measuring the same depth interval twice detects any loss at sufficiently fine resolution.

In the [modular clocks experiment](../atg/clocks/clocks.html), both readings of valuation parity are individually fair in the selected two-level sector. With class-dependent signs the joint clock changes the result with probability about 0.00391 at time one. The reduced clock never changes it. Switch to a common sign to make the clocks agree while keeping the same single-record channel.

[Note 53](../atg/phase-cost/atg-phase-cost.pdf) applies the same sign below half the first shell in depth to all four original copies. At any positive strength, equality of the joint and reduced relative entropy costs for this one phase is equivalent to independence of the stationary probe from the pointer. Two reversible devices with the same single-record channel can give different answers.

In the [position phase experiment](../atg/phase-cost/phase-cost.html), open **Shared sign**. Changing all 64 trials can hide their entire cost behind one forgotten bit. Keeping 32 prepared trials unchanged recovers part of the cost and restores the full rate in the large-sample limit. The calculation concerns a conditional two-level sector.

[Note 54](../atg/reference/atg-reference.pdf) applies the midpoint phase to every trial. Some arithmetic pairs stay unchanged and still carry the pointer sign. For the class-dependent device of Note 53 and the original coefficients, one reused sign retains at least 99.99998% of the full joint relative entropy rate. Independent resets retain close to half. A different reversible control can hide the orientation completely.

In the [reference experiment](../atg/reference/reference.html), move the fourth arm between the original pair and its partner. Three arm reversals change the pair. Four leave it unchanged. The partner and the test give opposite correlations before and after the intervention when the sign is shared.

**Does the arithmetic preparation force the same effective pointer variable to persist across trials?** One diffuse pointer can supply either a common sign or independent signs from different digits.

The local construction still has one chiral direction. Four-dimensional causal order and gravitational dynamics remain open.

## How to apply the framework

- **Compare arithmetic transformations.** For a reduced positive rational $q=a/b$, compare modular speed $|\log q|$ with arithmetic height $\log\max(a,b)$. The shift $101/100$ has speed about 0.010 and height about 4.615. The [measured geometry calculator](../atg/measured/measured.html) shows which primes contribute to the discrepancy.
- **Distinguish observables with equal indices.** In the [marked Bost–Connes model](../atg/thermal/README.md), the winding over 1 modulo 15 and the winding over 1 modulo 105 both give 6. Their signed heat traces distinguish them at every positive inverse temperature $\beta$. One contains the term $15^{-\beta}$ where the other contains $7^{-\beta}$.
- **Detect hidden dependence.** In the [sign experiment](../atg/sufficiency/sufficiency.html), compare three independent signs with signs whose product must be positive. Every pair has the same distribution in both models. The joint relative entropy detects one bit of dependence. Here the observations are probabilities, while the winding experiment uses signed integers.
- **Test a reversible algorithm.** Keep the random input visible, change one prime’s digits and record which other outputs change. The [dilation experiment](../atg/dilation/dilation.html) uses these finite tests to compute metric distortion. It also shows how two individually attainable bounds can compete for the same random digit.
- **Extend the Lie group calculation.** For another representation, choose a coroot and compute the distribution of its weights. Test whether the second variation of the local tensor cost recovers the invariant metric, as it does for the [split G₂ example](../atg/atg-lie.pdf). Extending compatible prices across different flats remains open.

## The open question

ATG takes the tensor sites as given. What would justify treating each prime as a separate site, even for the variables hidden by averaging?

An average can pass ordinary ATG comparison while its implementation draws randomness from another prime. For example, a fair sign at three sends 1 to either 1 or −1 with equal probability. A continuous exact implementation using finitely many independent adelic Haar samples must read the coordinate at two. Finite observations at odd primes alone give probabilities with odd denominators.

[Note 28](../atg/dilation/atg-dilation.pdf) gives a stronger test. For a fixed reversible transverse isometry, pair each prime’s inputs and outputs, including the auxiliary variables. Ask whether ATG can produce the map’s graph from the identity graph at arbitrarily fine resolutions. This holds exactly when each prime’s output depends only on its own input. In that case the map preserves the transverse distance under every integer dilation.

[Note 29](../atg/graph/atg-graph.pdf) gives a conditional answer. The observed average can pass every prime exchange while consuming a hidden binary digit. If one fixed reversible isometry on the data and seeds extends to a state-preserving automorphism of the algebra of simultaneous rational shifts, modular time forces the full graph comparison. The [shift experiment](../atg/graph/graph.html) shows how $8/7$ detects the hidden bit.

For closed unit-group averages, such a realization of the label law exists exactly when every first residue field is fixed. This is equivalent to preserving the original Haar probability rings. The unit law then splits across primes, and the realization preserves every dilated distance. Two Haar seeds always suffice. Measurable implementations with unbounded digit access can evade this criterion.

[Note 30](../atg/filtration/atg-filtration.pdf) distinguishes the auxiliary system from the operation that uses it. An additive quotient of genuine adelic replicas inherits the original finite levels. An observation retaining the separate rational shifts of each field also respects those levels, although it can merge labels. The trace, state and unfiltered whole-record exchanges on the simultaneous shift algebra alone allow changes to the seed digits.

For a reversible modular operation, one [common translation test](../atg/filtration/filtration.html) recovers every finite level. Add the same vector to two complete inputs. If this leaves the output distance unchanged, modular time forces that distance to equal the input distance. Equivalently, one pair of laws built from the transverse metric loses no relative entropy when the common origin is forgotten.

[Note 31](../atg/duality/atg-duality.pdf) gives a counterexample to deriving this test from additive Fourier self-duality. A reversible sign at three can commute with the measured operator and its Fourier symmetry while changing whether two outputs agree modulo three after a common translation.

The [Fourier window experiment](../atg/duality/duality.html) shows where the missing information lives. On the complete records, a window scaled by a reduced rational $a/b$ detects agreement modulo $b$. If the same Fourier implementation keeps such windows as position measurements, modular time recovers every level as soon as the denominators contain arbitrarily high powers of each prime. Requiring the implementation to preserve the full rational arrows even up to phases goes further and excludes every nontrivial randomized unit average.

[Note 32](../atg/windows/atg-windows.pdf) shows that the same Fourier implementation fixes every rational position window if the joint output law of the real coordinates and the finite ATG size depends only on the input position density. It suffices to check that one concentration statistic ignores every change of input phase. This still allows the nonlinear sign at two.

The condition concerns inputs anywhere in the ambient additive space. In the [phase experiment](../atg/windows/windows.html) a Fourier-compatible operation acts as the identity on the original shell. Outside it, two packets have the same input position probabilities while the probability of the $1/3$ window moves from zero to one.

[Note 33](../atg/phase/atg-phase.pdf) answers the phase question for ATG’s original asymptotic comparison. A reversible dyadic map on a single auxiliary coordinate at two commutes with additive Fourier transformation and fixes the integral shell. On 64 cells its tensor powers use one copy and entry height $4n$ bits, with both errors zero. A relative sign changes the probability of the $1/2$ window from one to zero. The resulting phase and answer table costs one extra bit per copy.

With the original position readout available, the result depends on when we can choose the measurement. In the [replica experiment](../atg/phase/phase.html), a shared choice for the batch has zero asymptotic overhead. Independent choices have positive cost.

[Note 34](../atg/replicas/atg-replicas.pdf) shows that even conditional expectations agreeing on every individual pair can use a shared switch. Retaining the algebra fixed by each separate exchange as the exact range forces the independent average. For a larger class of consistent expectations, a single two-pair overlap detects the independent and shared cases. An [experiment with the real depths](../atg/replicas/replicas.html) gives an intermediate value of $1/2$.

One fixed experiment recovers every mixed readout by linear processing. Place the signal and a reference in two arms, average their exchange, then measure position on one arm and the arithmetic output on the other. Repeating the paired expectation suffices even after erasing its swap decisions.

[Note 35](../atg/recovery/atg-recovery.pdf) shows that arithmetic modular sufficiency on the original shell leaves the cost of this paired experiment undetermined. Condition a faithful diagonal input prior on each paired outcome using the Petz transpose. Position is sufficient for these states exactly when it simulates the full readout. On rational grids this is equivalent to zero additional ATG cost.

In the [paired simulation experiment](../atg/recovery/recovery.html) two signals have identical position probabilities. On half the trials the reported position identifies the reference, and the arithmetic answer reveals the signal’s sign. The optimal worst-case simulation error is $1/4$ on one trial and tends to one on repeated trials, even with joint processing.

There is a single-time test on each grid. Add the paired yes effect to the identity and normalize to a state. At $t=\pi/\ln 2$, its modular flow preserves position exactly when that arithmetic answer is simulable from positions.

[Note 36](../atg/conditioning/atg-conditioning.pdf) reduces this test to coarse readings of the individual real clocks and a single question on the quotient. For a real vector $r$ and finite vector $x$ with rational content $c(x)$, is $c(x)\le \|r\|_2<2c(x)$? Scaling both by a nonzero rational preserves the answer.

Keep the labelled doubling intervals and the positive real chamber measurable from input positions. If waves inside this height band stay inside it, the conditional modular tests all pass. The [height experiment](../atg/conditioning/conditioning.html) shows how changing the finite content moves the interval and why a nonlinear sign can pass every position test while changing the arrow at $1/4$.

A 256-cell example respects Fourier symmetry, every integral change of frame and all joint self-dual resolution cuts. Two waves still have identical input positions and opposite answers to the height question.

[Note 37](../atg/symmetry/atg-symmetry.pdf) puts a copy of the calibrated Dirac operator on each of these same fields. A common record action preserving their sum of squared energies and the original shell can only permute whole fields and reverse the finite sign of each field. It relabels the real clocks, preserves the entire height and commutes with simultaneous rational dilations.

The [symmetry experiments](../atg/symmetry/symmetry.html) compare all 128 two-field energy actions up to phase. Eight preserve the shell. If different auxiliary slots act differently on a wave, even commutation with the signed operators and Fourier symmetry can leave both the clock and the height band unprotected.

**Can a weaker spectral condition on the same records still force conditional modular stability while allowing the nonlinear, arrow-changing operation of Note 36?**

## Working with the notes

The [series index](../atg/README.md) links the manuscripts, LaTeX sources, calculators and finite checks. Open the HTML experiments locally in a browser. Individual note directories list dependencies and build commands. The programs check finite examples and identities. The general arguments in the notes have not been independently peer reviewed.
