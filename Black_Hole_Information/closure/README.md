# BHI-08 · What must the observer retain?

[Black_Hole_Information](../README.md) · [Previous study](../sufficiency/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-08.pdf) · [LaTeX](bhi-08.tex) · [Offline experiments](closure.html) · [Calculator](closure.py) · [Checks](check_closure.py) · [Entropy minima](bounds.csv) · [Controller histories](histories.csv)

**Question** · Does the original arithmetic observer remain sufficient after an interaction? How precisely can one repeated preparation test this, and can a small reversible controller reuse its decisions?

**Computation** · The three calculations on [page 29 of BHI-07](../sufficiency/bhi-07.pdf#page=29) lead to different conclusions. The arithmetic inclusion leaves the transported experiment open. Once one specifies the experiment, its total conditional entropy loss at a single size detects exactly the requested scale. In the four-site control problem, reusing two bits of memory gives a short optimal schedule.

## 1 · Transport of the sufficient family

**Computation** · Keep the same retained algebra $B=D\bar\otimes R^H$ before and after the interaction. Here $D$ is the marked matrix block and $H$ rotates units of the arithmetic pointer $R$. Let $F$ average the rotations, $J=\operatorname{Ad}U$ and $D_g=U^*\alpha_g(U)$. Pages 2–7 give the following tests.

| What the observer retains after transport | Necessary and sufficient condition for all $g\in H$ |
| --- | --- |
| Data matrices | $D_g\in 1\otimes R$ |
| Depth and bare rational pointer arrows | $D_g\in D\otimes 1$ |
| The whole algebra $B$ | $D_g$ is a scalar character |

**Computation** · If $X\mapsto FJ(X\otimes 1)$ is injective, the second row forces the third. Page 6 gives a quantitative bound using the smallest retained amplitude and a uniform test of the pointer. A character modulo four shows how the implication can fail without injectivity.

**Computation** · A sign on one of the four odd residue classes modulo eight has average $1/2$. On two independently coupled sites the paired signal drops to $1/4$. The interaction preserves the positions and the reference laws. By varying the interaction with the tested list one can even pass growing finite lists of transported pointer checks while keeping this deficit. The construction uses increasing resolution. Its cost in a more restrictive geometric model remains open.

## 2 · The entropy test at a single size

**Computation** · Write $q=n-1=2k+1$ for the survivors. Use the repeated clock preparation conditioned on weight $k+1$. For a channel $T$ on that weight which fixes each word projection and commutes with every site permutation, let $\Delta_q=1-c_1$ be the raw deficit on a single exchange. Let $\mathcal L_q=S(T\omega_q)-S(\omega_q)$ be the total conditional entropy increase in nats. Pages 8–12 give

$$
\mathcal L_q=\Theta(q\Delta_q),\qquad
\mathcal L_q=o(1)\ \Longleftrightarrow\ \Delta_q=o(1/q).
$$

**Computation** · The lower bound uses disjoint triples. The three possible locations of a minority bit distinguish two nonzero Fourier phases, giving a strict entropy increase after averaging. The upper bound uses the change in spectral degree on a fixed weight. Neither bound needs an extension. The test itself is a choice of transported state beyond the original two reference laws.

**Computation** · At fixed deficit it suffices to minimize over mixtures of at most two spectral degrees. Extension from $q$ to $Q$ means that the channel comes from a larger central weight by adjoining fixed opposite bits. This tests the channel on a specified subspace. At $q=31$ and $\Delta=3/4$, the minimum is about $0.01737250436$ nats. Extension to $Q=127$ raises it by about $1.902$ millionths of a nat.

**Computation** · For fixed $\alpha>0$ and $\Delta_q=\alpha/q$ the minimum tends to $0.006606026\,\alpha$ nats, even with arbitrarily long finite extensions. At this scale the sharp limiting bounds for the ratio $\mathcal L_q/(q\Delta_q)$ differ by about 0.22%. Exponentially small positive deficits require a different upper constant. Pages 13–17 give the derivation.

**Computation** · If only $\liminf\mathcal L_q/q=0$ is known, successive deletion errors $o(q^{-2})$ on the adjacent coefficient suffice. Full dephasing with probability $1/q$ shows that $O(q^{-2})$ can fail. Page 18 also gives a finite estimate in terms of the accumulated errors and the terminal loss.

## 3 · Reusing the controller

**Computation** · The promise consists of the three weights $N/2$ and $N/2\pm1$. Complement the central weight with a specified sign and act identically on the neighbors. A visit applies an occupation-preserving gate to a single site and the mobile memory. The schedule is independent of the input.

**Computation** · For $N=4$, one charged bit and one neutral bit suffice in eleven visits. Both return to zero on all fourteen promised words. Pages 22–24 give the exact gates, phases and finite lower-bound calculation for reversible permutations with the two bits. Two solvers excluded all 881 inequivalent shorter schedules left after the elementary reductions. There is no independently certified proof trace. The search allows arbitrary action on the two unused words.

**Computation** · Pages 19–21 count a common classical record once. For fixed charge range a sublinear record still forces a superlinear sum of worst-case fresh query budgets for predicting currents. Mutable sites can carry information forward, so this does not exclude linear physical visits. Pages 25–26 give a general upper bound of $O(N^4\log^{5.573}N)$ visits with bounded memory and exact algebraic rotations, including cleanup. The cost of synthesizing those rotations is separate.

## Reproduction

**Computation** · Run these commands in this directory. The calculator uses standard Python 3.10 or later. The checks require NumPy. The two commands producing CSV files can be compared directly with the stored tables.

~~~
python3 closure.py --q 31 --extension 127 --delta 3/4
python3 closure.py --table
python3 closure.py --histories
python3 -B check_closure.py
~~~

**Computation** · The optional exhaustive search uses the `python-sat` package, tested with version `1.9.dev28`. The explicit schedule, charge conservation, final sign and cleanup can all be checked without that dependency. The search runs both CaDiCaL 1.9.5 and MiniSat 2.2.

~~~
python3 closure.py --search
pdflatex -halt-on-error bhi-08.tex
pdflatex -halt-on-error bhi-08.tex
~~~

**Computation** · Spectral eigenvalues of the distance matrices and interpolation weights are computed exactly. The calculator evaluates entropy in floating point. The [offline companion](closure.html) uses precomputed finite minima. It also evaluates the signs, the deletion example and the eleven-visit program locally. The study cites the sources used in the derivations. These are working calculations for marked arithmetic records, pending independent review. They do not identify a physical black-hole interior.

## Next computations in priority order

1. **Question** · Can the calibrated geometry bound the resolution of the hidden phases? **Expectation** · Derive a uniform test from a finite one under a justified cost bound. Bounded-cost evasion would leave accessibility as an independent input.
2. **Question** · How accurately must the channel preserve positions and permutation symmetry? **Expectation** · Obtain a tolerance in the replica count. A counterexample would identify the need for additional coherence tests.
3. **Question** · Can short schedules be composed while returning the memory clean? **Expectation** · Construct a scalable program or bound the cost of fresh information in a mutable controller. A superlinear lower bound would separate charge routing from control.
