# BHI-03 · Recovery, resources and arithmetic correlations

[Black_Hole_Information](../README.md) · [BHI-02](../codes/bhi-02.pdf) · [Foundations](../../Foundations/README.md)

[Study](bhi-03.pdf) · [LaTeX](bhi-03.tex) · [Offline experiments](recovery.html) · [Calculator](recovery.py) · [Checks](check_recovery.py) · [Data](affine.csv)

**Question** · Can arithmetic records protect a full matrix algebra, implement the recovery and generate the correlation required for the code?

**Computation** · The marked two-level record has arithmetic density $\rho=\operatorname{diag}(2/3,1/3)$. On $n=2m$ records let $S$ project onto total occupation $m$ and let $F$ flip every bit. The common modular average of $F$ is $G=FS$. The two sign projections of BHI-02 are $\Pi_s=(S+sG)/2$ for $s=\pm1$. We allow the decoder to know which records were lost. The same decoder must work on every vector in the specified code and every contraction in the protected algebra.

## Results and hypotheses

| Pages | Result |
| --- | --- |
| 2–4 | **Computation** · On the entire original sign space, any noncommutative algebra preserved as a set by replica permutations has worst pair-loss error at least one. A factor breaking that symmetry has zero limiting rate if its uniform error vanishes. Its possible matrix sizes satisfy an integer divisibility test. |
| 5–6 | **Computation** · Label the records by a binary extension field, require zero sum of the occupied labels and take affine-invariant vectors. This subcode recovers all matrices exactly after any pair loss. At 32 records the positive dimension is 10,187. The rate tends to one logical qubit per record, while the fraction of the original sign space retained is asymptotic to $n^{-3}$. |
| 7–8 | **Computation** · A different construction keeps a fraction tending to one. It uses ordered pairs of records arranged on a graph. After deleting the affected generators a rotation of the remaining ones gives a uniform error bound for a growing factor. |
| 9–11 | **Computation** · A swap across one known loss costs exactly two bits of shared tensor index in the ATG model. A fixed schedule of point-to-point messages needs at least $n-3$ links. One mobile qubit suffices in three passes. A slower protocol conserves occupation at each step with bounded working memory. |
| 12–15 | **Computation** · With one extra interchangeable replica, discarding it and conditioning on occupation leaves only an abelian common exact algebra after any single loss for $n\ge5$. This allows arbitrary gauge systems. A consistent source grouped in nines with the same one-site laws protects a qutrit per block and has a second, unprotected qutrit. |
| 16–22 | **Computation** · Relative phase comparisons generate the global correlation from coherent inputs. Starting from the arithmetic product, the Petz transpose of a common-time parity measurement generates it using one retained outcome bit. Preserving both references on average requires joint access for this update. Exact sufficiency for this experiment forces precisely the split into signs at balance. |
| 23–24 | **Question** · Can a factor breaking the symmetry use every original label along a subsequence? Can linear communication coexist with occupation conservation? What does the full sign instrument cost? |

**Theorem** · The erasure criteria come from [Knill and Laflamme, Theorem 3.2](https://arxiv.org/abs/quant-ph/9604034) and [Bény, Kempf and Kribs, Theorem 2](https://arxiv.org/abs/quant-ph/0608071). For the reverse channel see [Hayden, Jozsa, Petz and Winter, Eq. (8)](https://arxiv.org/abs/quant-ph/0304007) and [Foundations 35](../../atg/recovery/atg-recovery.pdf).

**Expectation** · The arithmetic state supplies a definite posterior once the experiment is specified. A principle requiring the experiment, the extra structure for pair recovery and the identification of a physical interior remain open. These calculations concern a finite arithmetic model and have not been independently peer reviewed.

## Reproduce the calculations

**Computation** · Open [recovery.html](recovery.html) locally. The four experiments compare the affine rate with the retained fraction, price the two operators, vary the number of nine-site blocks and vary the coherence of the local preparation. Keep the other files in this folder for local links.

**Computation** · Run from this directory with Python 3.10 or later. The calculator uses only the standard library. The fourteen checks also use NumPy. Run pdfLaTeX twice to rebuild the study.

~~~sh
python3 recovery.py --records 32 --coherence 99/100
python3 recovery.py --table | diff - affine.csv
OPENBLAS_NUM_THREADS=1 python3 -B check_recovery.py
pdflatex -halt-on-error -interaction=nonstopmode bhi-03.tex
pdflatex -halt-on-error -interaction=nonstopmode bhi-03.tex
~~~

**Computation** · The affine table uses powers of two from 8 through 1,024. The calculator accepts even sizes from 4 through 4,096 for the pair ranks and the phase test. The reported distances use half the trace norm for states and the operator norm of the vector equations for recovery. Entropies in nats use natural logarithms. Rates in bits use base two.
