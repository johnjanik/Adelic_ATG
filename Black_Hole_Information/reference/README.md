# BHI-06 · Who protects the reference?

[Black_Hole_Information](../README.md) · [Previous study](../selection/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-06.pdf) · [LaTeX](bhi-06.tex) · [Offline experiments](reference.html) · [Calculator](reference.py) · [Checks](check_reference.py) · [Prices and fidelities](bounds.csv) · [Transfer counts](transfers.csv)

**Question** · Does Adelic ATG intrinsically require recovery of the entire conditional state, including its entanglement with a reference?

**Computation** · The current comparison permits channels with arbitrarily poor physical recovery even when the flag is retained and maps on the reference are forbidden. The marked arithmetic representation supplies a quantitative test for this failure. The comparison does not require that the channel pass it. These are working results without independent peer review.

## The reference test

**Computation** · Use $n=2m$ marked doubling records, condition on balance and retain the sign. With one known loss, a logical basis consists of the $d=\binom{2m-1}{m}$ survivor words of weight $m$. The two possible survivor weights identify the embedding to undo. Use squared overlap with a purification of the normalized sign projection as entanglement fidelity.

**Computation** · Pages 2–4 compare ideal erasure with the same erasure followed by independent attenuation of survivor coherences. At attenuation factor $g=1/2$, local dyadic maps in both directions have height at most $k$ on $k$ copies and act trivially on every spectator. The inverse fails positivity. Both survivor marginals at the marked references agree exactly. At 32 records the best entanglement fidelities are 1 and about 0.000144. A collective decoder on $k$ independent copies achieves exactly the $k$-th power of the single-copy optimum.

**Computation** · Page 5 gives a short test when the channel fixes the logical word projectors. The return probability of one equal superposition equals its entanglement fidelity. Exact preservation of that state's relative entropy against the logical trace is equivalent to transmission up to a diagonal unitary.

**Computation** · Pages 25–26 remove the hypothesis of perfect word transmission. Write $v=|1\rangle\langle0|$ for the marked doubling arrow and $L_{ij}=v_i v_j^*$ on the survivor weight. For a logical channel $T$, put

$$
\Delta=1-\frac{1}{m(m-1)}\sum_{i\ne j}
\operatorname{Re}\operatorname{tr}_d(L_{ij}^* T^*(L_{ij})).
$$

**Computation** · Here $\operatorname{tr}_d$ is the normalized trace. The average of the opposite steps has spectral gap $4/n$ on the matrix space. Consequently

$$
\frac{\Delta}{2}\le 1-F_e(I/d,T)\le \frac{n\Delta}{4}.
$$

**Computation** · The upper coefficient is attained. For noise given by the opposite-step channel itself, $\Delta=4/n$ and even the best additional decoder gives only $1/[(n-1)(n-2)]$ fidelity. The distinction between $O(1/n)$ and $o(1/n)$ is operational.

## Three computations from BHI-05

| Pages | Result | Remaining question |
| --- | --- | --- |
| 6–12 | **Computation** · For separable effects, parity is stable if the sum of the marginal errors relative to balance tends to zero and one known loss has vanishing conditional infidelity. A recursive partition makes every individual relative error vanish and recovery approach perfection uniformly over lost sites, while every full equatorial parity report is at chance. | **Question** · Can independent local measurements with classical processing realize the same failure? |
| 13–18 | **Computation** · For the original crossing swap, a unit charge range implies at least 2.5 visits per site asymptotically. A linear itinerary supports every required charge trajectory with externally chosen switches. Its construction restores occupied internal sites. | **Question** · Can a bounded clean controller generate and erase the decisions within a linear visit budget? |
| 19–24 | **Computation** · A dyadic operation on complement pairs has exact price $\log_2(7\ell+1)$ shared bits per copy for $\ell=m+1$. This establishes leading cost $\log_2 n+O(1)$ under the two reference constraints. Requiring any fixed positive input entanglement fidelity raises the leading cost to $2\log_2 n+O(1)$. | **Question** · What is the exact minimum over all two-reference updates, including those moving words between pairs? |

**Computation** · At 32 records the rank bounds for the unrestricted price are 33 and 120. The new update reaches 120, improving the earlier 356 after tracing the Kraus register. Every permutation-covariant competitor at or below that price dephases the balanced pair labels. Perfect transmission of an incoming purification requires rank at least 289. The lower bound applies without permutation covariance. The posteriors still allow exact recovery of a fresh purification after an ideal single loss. This last fact does not restore coherence lost during the update.

**Theorem** · The underlying criteria and comparison are [Knill and Laflamme, Theorem 3.2](https://arxiv.org/abs/quant-ph/9604034), [Hayden, Jozsa, Petz and Winter, Eq. (8)](https://arxiv.org/abs/quant-ph/0304007) and [Arithmetic tensor geometry, Definition 5.1 and Lemma 5.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex). For the graph property see [Kolmogorov and Rolínek, Definition 1](https://arxiv.org/abs/1405.7828). The study includes the linear size argument with explicit constants.

## Reproduction

**Computation** · Open [reference.html](reference.html) locally and toggle the random exchange to compare the two noise examples. The calculator requires Python 3.10 or later. The 18 tests also require NumPy. Lengths in the partition examples are very large, so the calculator evaluates the analytic bounds. The small graphs in the tests illustrate the path mechanism and use external settings. Computational evidence is separate from the asymptotic arguments.

~~~sh
python3 reference.py --n 32 --g 1/2 --depth 16 --charge 1 --votes 1
python3 reference.py --table | diff - bounds.csv
python3 reference.py --blocks | diff - transfers.csv
OPENBLAS_NUM_THREADS=1 python3 -B check_reference.py
pdflatex -halt-on-error -interaction=nonstopmode bhi-06.tex
pdflatex -halt-on-error -interaction=nonstopmode bhi-06.tex
~~~

**Expectation** · The physical interpretation still requires a specification of which operations and correlations must be accessible. Page 28 ranks the next three computations.
