# BHI-05 · When does recovery force parity?

[Black_Hole_Information](../README.md) · [Previous study](../whole/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-05.pdf) · [LaTeX](bhi-05.tex) · [Offline experiments](selection.html) · [Calculator](selection.py) · [Checks](check_selection.py) · [Bounds](bounds.csv) · [Rational Kraus entries](kraus.csv)

**Question** · Does Adelic ATG require an extreme experiment that leaves every proper subsystem unchanged, and must the decoder retain its outcome?

**Computation** · Ordinary arithmetic tensor comparison does not require either choice. At contrast $1/2$ a local dyadic matrix transforms a sharp flag into a noisy one. Its inverse is also a legal arithmetic restriction and has negative entries. These experiments are mutually comparable on tensor powers, with different physical decoding probabilities. Complete erasure is a forward comparison that preserves the unread channel. A growing factor can survive even if no sign was measured.

## The conditional result

**Computation** · Work on the marked two-state records with the product trace and the product of $\operatorname{diag}(2/3,1/3)$. The balanced shell consists of the words with exactly half their bits set. Use the measurement transpose at a reference, then condition on balance. A sign is the eigenvalue of the product of equatorial spin observables on this shell. Equal local phases give the original complement sign. Averaging the common modular time removes the off-balance coherences.

**Computation** · Pages 20–22 allow arbitrary finite independent local measurements, a stochastic binary report and a shared choice of setting independent of the input. Demand uniform error below one for every logical contraction on each entire conditional support after any known single erasure. Both supports must have exactly half the balanced dimension. Adjacent local outcomes have to give opposite reports. This forces equatorial parity, up to phases and relabelling. A decoder needs access to the sign. It need not be on a particular pointer.

**Computation** · Pages 23–24 give a quantitative result with a different test. Assume both effects are separable and the transpose leaves every proper marginal unchanged at both references. For a proposed equatorial parity, draw a fair sign and input the maximally mixed state on its balanced eigenspace. Let $e$ be the least wrong-report probability over those parities, allowing relabelling. Let $F$ be the average, over the reported branches at balance, of the best squared overlap with a purification after losing one known site. Then

$$
e\ \le\ 1-F\ \le\ 2e(1-e).
$$

**Computation** · For a fair sign at uniform contrast $\lambda$, the optimal entanglement fidelity is $(1+\lambda^2)/2$. At half contrast the probability of guessing a sign correctly is $3/4$ and the fidelity is $5/8$. After complete erasure both fall to $1/2$. Page 24 gives a six-site nonseparable example with perfect recovery whose phase pattern cannot come from any equatorial product.

**Expectation** · A physical argument for requiring full conditional recovery would give a reason to preserve an appropriate experiment. This requirement has not been derived from the arithmetic data. These working results have not had independent peer review.

## Three calculations from BHI-04

| Pages | Result | Unresolved issue |
| --- | --- | --- |
| 2–7 | **Computation** · A single decoder for each known pair works on the entire balanced shell. At error $O(1/q)$ for $q$ protected qubits, a sufficient length satisfies $\log n=O(q^{11}\log^2 q)$. On a sign sector, compressing to an odd-dimensional range of singlet projections gives $n>4/\varepsilon^2$ for one protected qubit. | **Question** · Is polynomial length possible? The construction uses a chosen hierarchy and the rate vanishes. |
| 8–13 | **Computation** · A fixed route with a clean bounded carrier complements balanced words by prefix operations. Permutation controls give polynomial visits. Exact algebraic gates give an explicit $O(N^6)$ bound. For a carrier with charge range one and no additional charged helpers the asymptotic ratio of visits to active sites exceeds 2.026. | **Question** · Can a larger constant times $N$ visits suffice with arbitrary jumps? |
| 14–18 | **Computation** · Count independent charge transfers and optimize two diagonal updates with the sign kept. At 32 records the lower bound for every admissible operation is rank 33. The effect alone has rank 18. | **Question** · Can an update mixing balanced words lower the class minima? |

**Computation** · The following are ranks at 32 records. Take their base-two logarithm for the asymptotic price in shared bits per copy. The two columns refer to auxiliary outputs. The separate classical flag is retained in both.

| Instrument | Auxiliary kept | Auxiliary traced |
| --- | ---: | ---: |
| **Computation** · Earlier moduli 4 and 5 | 625 | 387 |
| **Computation** · Opposite residues modulo 17 | 1156 | **356** |
| **Computation** · Seven modes modulo 20 | **576** | 372 |

**Computation** · The traced minimum holds for the real diagonal class on page 15. The retained minimum additionally assumes a common period from 17 through 33. The two bold entries use different operations. For the last row, use the 18 corrections in [kraus.csv](kraus.csv) together with $A_{s,0}=M_s$. At word weight $w$ select column $(w-16)\bmod 20$. The entries already include the factor $1/2$.

**Theorem** · The exact erasure criterion is [Knill and Laflamme, Theorem 3.2](https://arxiv.org/abs/quant-ph/9604034). The measurement transpose uses [Hayden, Jozsa, Petz and Winter, Eq. (8)](https://arxiv.org/abs/quant-ph/0304007). For the comparison use [Arithmetic tensor geometry, Definition 5.1 and Lemma 5.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex). See the study for the primary references and the dependence on [BHI-04](../whole/bhi-04.pdf).

## Reproduction

**Computation** · Open [selection.html](selection.html) locally to explore lengths, visits, instrument costs and retention. The Python calculator needs Python 3.10 or later. The 19 tests also require NumPy. The calculator evaluates the swap predicates directly. Its counter excludes the gates used to compute and erase those predicates. The paper includes them in the asymptotic visit bounds.

~~~sh
python3 selection.py --qubits 1048576 --bits 1100
python3 selection.py --table | diff - bounds.csv
python3 selection.py --gram | diff - kraus.csv
OPENBLAS_NUM_THREADS=1 python3 -B check_selection.py
pdflatex -halt-on-error -interaction=nonstopmode bhi-05.tex
pdflatex -halt-on-error -interaction=nonstopmode bhi-05.tex
~~~

**Computation** · The bounds table covers even lengths 6 through 256. A blank in the single-qubit lower bound means that the sign space has odd dimension and cannot contain a unital qubit. Blanks for the opposite-residue construction mark even periods. The finite tests include all 4,706 balanced inputs up to length 14 and exact reconstruction of the period-20 Gram matrix.

**Question** · Page 26 ranks the next computations. The first asks how accurately proper marginals must be tested when balance itself becomes rare.
