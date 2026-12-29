# BHI-10 · What does it cost to hide a signal?

[Black_Hole_Information](../README.md) · [Previous study](../stability/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-10.pdf) · [LaTeX](bhi-10.tex) · [Offline experiments](resources.html) · [Calculator](resources.py) · [Checks](check_resources.py) · [Prices](costs.csv) · [Residue labels](packing.csv) · [Arrow list](arrows.csv) · [Gate table](gates.csv) · [Histories](histories.csv) · [Schedule search](cuts8.cpp) · [Carrier certificates](carrier.py)

**Question** · How expensive is the spectral channel, how short can an arithmetic pointer test be, and what does live memory buy a reversible controller? These are the three questions on [page 28 of BHI-09](../stability/bhi-09.pdf#page=28).

**Computation** · A cheap way of destroying a signal can be much easier to build than a particular channel that destroys it. The cost depends on whether one prices the reduced operation, its working register or the differential on the actual pointer. This study gives a sharp order when the last two conditions are imposed on realizations of the same channel.

## 1 · What it costs to miss an opposite arrow

**Computation** · On the central slice of odd $q=2k+1$ survivors let $d=\binom qk$. The counterexample in [BHI-09](../stability/bhi-09.pdf#page=16) protects the projection $P$ onto low incidence degrees and dephases the complementary space after compression. Write $r=\operatorname{Tr}(P)/d$ and $t=\operatorname{Tr}((I-P)\omega)$. Both decay exponentially at the indicated fixed cut.

| Experiment or tensor | Result |
| --- | --- |
| Exact spectral channel on the slice, $r<1/2$ | The minimum pure environment dimension over complex amplitudes is $d+1$. |
| Rational isometry with a separate environment site | The shared amplitude cost is $\log_2 d+O(\log q)$ bits per copy. Keeping both density indices doubles the leading term. |
| Reduced channel with the full extension on [page 2](bhi-10.pdf#page=2) | The price lies between $6\log_2 q-O(1)$ and $9\log_2 q+O(1)$ bits. |
| Purification of the probe | Trace distance to the unchanged purification is at most $\sqrt{2t-t^2}$. |
| Normalized trace with no reference | The state is fixed exactly. |
| Purification of the trace | Trace distance to the output of word dephasing is at most $u=\sqrt{1-(1-r)^3}$. At error $\delta$, a pure environment still needs at least $d(1-\delta-u)$ states. |

**Computation** · [Pages 8–9](bhi-10.pdf#page=8) give a cheaper failure of the one-probe inference. Project each site sign off the protected sector and average uniformly over the $q$ choices. Total probe entropy gain vanishes, word errors are exponentially small, and the scaled raw and return deficits tend to 4 and 8. For any unital permutation-covariant example with word error $o(1/q)$, fewer than $q-1$ independent Kraus matrices would preclude such a failure.

**Computation** · [Pages 10–14](bhi-10.pdf#page=10) impose the calibrated differential on a single multiplier on the fixed arithmetic window, with no additional randomness. For exact permutation covariance, word error $o(1/q)$ and a fixed positive differential cap, the least order of the log Kraus rank needed for a return deficit bounded below by a positive multiple of $1/q$ is

$$
\Theta\!\left(\log q\,(\log\log q)^2\right).
$$

**Computation** · The same order holds for the least shared amplitude price of a rational reversible realization with one separate independent register. The geometric bound concerns the common multiplier. The finite rational implementation realizes its trace-averaged channel. The calculation assigns no rational entry height to a continuous real phase.

**Computation** · Compactness limits the mass of nonconstant diagonal amplitudes. The adjacent exchange energy then requires a growing spectral degree, hence a growing permutation representation. The matching construction assigns signed masks of $h$ sites to equal numbers of residues modulo a least common multiple. Unused cells act as identity. With $h$ of order $(\log\log q)^2$ a phase of order $1/\sqrt h$ suffices. With $h=\lceil(\log\log q)^3\rceil$ even the full commutator tends to zero. The numerical packing table uses $m\ge3$ for the smallest examples. Its last columns use the unmodified signs. [Page 11](bhi-10.pdf#page=11) bounds the differences caused by protecting the probe.

## 2 · A single measured arrow

**Computation** · Fix a commutator cap $C$ on the same pointer. Choose the first prime $p>2^j(j+1)^4$ and the next multiple $a$ of $2^j$ above $p$. [Equation (7)](bhi-10.pdf#page=16) uses only the error on $a/p$. In the proof, modifying just the $p$ coordinate makes a point divisible by $p$ at metric cost at most $1/(1+\log p)$. Transport reaches a region where unit rotations at two have small diameter. The edit is a comparison of values of a Lipschitz function.

**Computation** · For a bounded number of tests, accuracy $\epsilon$ at fixed $C>0$ requires logarithmic height of order $1/\epsilon$ and absolute error amplification $\exp(\Theta(1/\epsilon))$. These matching orders concern uniform estimates from whole-graph errors as on [page 19](bhi-10.pdf#page=19). Conditional errors on the rare source set have bounded amplification. At $j=16$ the arrow is $5473697792/5473632257$ and the coefficient on the whole-window error is about $104629$. At $j=32$ it exceeds $10^8$.

**Computation** · [Page 20](bhi-10.pdf#page=20) gives the tradeoff with a growing number of tests. Even arbitrarily long lists require logarithmic height $\Omega_C(\epsilon^{-2/3})$. Attainability in that regime remains open.

## 3 · What can stay live

**Computation** · The crossing task complements balanced inputs and fixes their neighboring weights. Each visit couples a mobile register to one bit and preserves their summed occupation. All memory returns clean. The upper bounds below concern different kinds of control.

| Controller | Eight-site result |
| --- | --- |
| Static list of clean six-site blocks and permutations | Impossible on the entire balanced slice by [BHI-09](../stability/bhi-09.pdf#page=26). |
| Individual reads and one live decision bit controlling completed calls | Two noncommuting updates give an order-three action. Four mixed pairs give the required complement. |
| Fixed pairs with temporary workspace for decisions | Four calls are necessary and sufficient. The construction uses at most 160 visits and 32 neutral states per charge on the three-weight promise. |
| One full sweep followed eventually by its reverse | 22 visits are necessary and sufficient, including coherent controllers. The witness uses 53 neutral states per charge and fixes every unbalanced word. |
| Arbitrary fixed visit order | The minimum is between 20 and 22. The neutral minimum is unknown. |

**Computation** · [Pages 25–27](bhi-10.pdf#page=25) give the general exclusion through 19 visits, a signed integer certificate for the last four reversed sweeps and a test using orthogonal supports of reduced carrier states. The displayed lower bounds for the neutral register apply to the specified route.

**Computation** · [Pages 28–29](bhi-10.pdf#page=28) give linear visits for all sizes with one charge bit and $N$ neutral bits. A fixed sequence of optional swaps first removes most opposite mismatches, then gathers the rest in a smaller set. The switch settings may depend on the entire stored input. This prices the number of visits only. Linear visits with bounded neutral memory remain open.

## Reproduction

**Computation** · Run from this folder with Python 3.10 or later. The calculator imports the sibling BHI-09 spectral recurrence and gate replay. The checks and carrier program require NumPy. The offline HTML is self-contained. The 31-page manuscript uses the same LaTeX setup as BHI-09.

~~~
python3 -B resources.py --q 8191 --depth 16 --word 01010101
python3 -B resources.py --table costs
python3 -B resources.py --table packing
python3 -B resources.py --table arrows
python3 -B resources.py --table histories
OPENBLAS_NUM_THREADS=1 python3 -B check_resources.py
python3 -B carrier.py
pdflatex -halt-on-error bhi-10.tex
pdflatex -halt-on-error bhi-10.tex
~~~

**Computation** · The optional enumeration uses C++17 and the GNU standard library. The short sweep check runs independently of the general enumeration. The complete 19-visit run checked 1,026,384,072 schedules up to reversal and site renaming and took about 22 minutes on one core. The counts and general argument are on [page 25](bhi-10.pdf#page=25). The last command repeats just the longest part.

~~~
g++ -std=c++17 -O3 -march=native -Wall -Wextra cuts8.cpp -o /tmp/bhi10-cuts
python3 -B carrier.py /tmp/bhi10-cuts
/tmp/bhi10-cuts 8 18
/tmp/bhi10-cuts 8 19 19
~~~

**Computation** · The gate table uses one-based sites and the charge and neutral address convention on page 24. The certificate search uses zero-based sites and visits, with site zero as the least significant bit of the input integer. A numerical linear program suggested the final signed equations. Verification needs only integer arithmetic. The tests replay every promised and unpromised input, check both support cliques and exercise a fixed 96-site itinerary on eight equal-weight pairs.

**Expectation** · These are working mathematical results for marked finite data and the specified representation. They need independent review. No black-hole interior or dynamical choice of these measurements has been derived.

## Next computations in priority order

1. **Question** · How stable is the joint price under approximate permutation covariance? **Expectation** · Find a threshold or a low-rank counterexample. Failure would make the physical justification for exact symmetry decisive.
2. **Question** · Can a growing list attain the lower height exponent $2/3$? **Expectation** · Derive a transport plan with a full error budget. Failure would expose an obstruction beyond the inaccessible region used for the lower bound.
3. **Question** · Can a linear route forget its decisions? **Expectation** · Determine the unrestricted eight-site minimum and test a bounded-memory sparse route. Failure would separate charge routing from accessible reversible control.
