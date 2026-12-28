# BHI-04 · Uniform recovery on every sign label

[Black_Hole_Information](../README.md) · [BHI-03](../recovery/bhi-03.pdf) · [Foundations](../../Foundations/README.md)

[Study](bhi-04.pdf) · [LaTeX](bhi-04.tex) · [Offline experiments](whole.html) · [Calculator](whole.py) · [Checks](check_whole.py) · [Data](costs.csv)

**Question** · Can we retain every label of either original sign code and recover a growing matrix factor after any known pair loss?

**Computation** · The proposed construction answers yes on a subsequence. It uses a fixed hierarchy of sites, chosen before the loss. Its uniform operator error tends to zero, its protected dimension tends to infinity and its rate tends to zero. The construction is an existence argument with very large lengths. It has not been independently peer reviewed.

## How to check the argument

**Computation** · The code is the entire range of $(S+sFS)/2$, where $S$ projects onto words of weight $n/2$, $F$ flips every bit and $s=\pm1$. No exceptional word is removed. The protected algebra is a unital $M_{2^q}$ inside that space. Every logical contraction and every vector use the same map for a given erased pair. The full matrix algebra of the sign space still fails this test.

| Pages | Result |
| --- | --- |
| 2–4 | **Computation** · Pinching by the pair sectors suffices. A chosen expansion of the length in a power-of-two base produces at least $L$ raw qubits for every word, including at the two neighboring weights. |
| 5–6 | **Computation** · A physical bit flip connects at most eight sectors in either direction. Between connected sectors, deleting at most 16 entries per qubit list gives matching actions. |
| 7–9 | **Computation** · A deterministic local choice of separated positions and continuous swaps prevent one insertion from changing the action everywhere. A graph distributes the remaining disturbance across anticommuting generators. |
| 10–11 | **Computation** · Averaging intertwiners bounds the whole logical unit ball with error $O(1/q)$. The length grows with $\log n=\Theta(q^{100}\log q)$. The chosen order breaks replica symmetry. |
| 12–14 | **Computation** · For the original single-loss swap, a bounded charge carrier needs quadratic travel on a line and quadratic visits in repeated sweeps in one order. A clean construction on fixed sites uses $\exp(O(\log^2 n))$ visits with bounded memory. Linear visits on arbitrary routes remain open. |
| 15–18 | **Computation** · Any instrument in the two-reference class costs strictly more than the effect. The positive square-root update costs $2\log_2(n+2)$ bits in the rational coefficient representation. A dyadic instrument attains that price with an auxiliary output. |
| 19–20 | **Computation** · Two consecutive occupation moduli yield a cheaper dyadic instrument from eight records onward. It agrees on both references and on balanced inputs. Coherences across weights may differ. The optimum over all instruments is open. |
| 21–22 | **Computation** · A local dyadic channel can erase the sign. With both sets of proper marginals preserved by the transpose, common modular time and replica symmetry, the extreme nonconstant binary effects are precisely the two parity effects. The choice of this task and retention are additional. |
| 23–24 | **Question** · How small can the lengths be, how many visits suffice on unrestricted routes, and how much does optimizing over instruments save? |

**Theorem** · The exact erasure criterion is [Bény, Kempf and Kribs, Theorem 2](https://arxiv.org/abs/quant-ph/0608071). The measurement transpose uses [Hayden, Jozsa, Petz and Winter, Eq. (8)](https://arxiv.org/abs/quant-ph/0304007). The rational comparison uses [Arithmetic tensor geometry, Definition 5.1 and Lemma 5.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex).

## Reproduce the calculations

**Computation** · Open [whole.html](whole.html) locally. **All labels** plots the analytic bound at selected even values of $q$. **Transport** counts cut crossings and line distance. **Update** compares tensor prices with the auxiliary output kept or traced out. **Parity** varies the probability that the original sign bit is retained.

**Computation** · The command-line calculator uses Python 3.10 or later and the standard library. The sixteen small-case and matrix checks also need NumPy. The carrier simulator evaluates Boolean predicates directly. Its counters exclude predicate visits. The estimate on page 14 includes their compilation. The length calculator uses integer upper bounds on color counts and a rounded double logarithm of the length.

~~~sh
python3 whole.py --qubits 65536 --records 32 --bits 00111100
python3 whole.py --table | diff - costs.csv
OPENBLAS_NUM_THREADS=1 python3 -B check_whole.py
pdflatex -halt-on-error -interaction=nonstopmode bhi-04.tex
pdflatex -halt-on-error -interaction=nonstopmode bhi-04.tex
~~~

**Computation** · The table lists even sizes from 2 through 256. The residue columns start at six records. Ranks become bits by taking base-two logarithms. At 32 records the rank lower bound for all admissible instruments is 21. The rational coefficient form of the positive update has price $\log_2 1156$. The residue instrument with moduli 4 and 5 costs $\log_2 625$ with its register and $\log_2 387$ after tracing it out.

**Expectation** · These finite record models still need a physical account of the chosen hierarchy, the joint survivor operations and the meaning of the protected degrees of freedom.
