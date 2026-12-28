# BHI-07 · Which arrows must survive?

[Black_Hole_Information](../README.md) · [Previous study](../reference/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-07.pdf) · [LaTeX](bhi-07.tex) · [Offline experiments](sufficiency.html) · [Calculator](sufficiency.py) · [Checks](check_sufficiency.py) · [Correlations and losses](bounds.csv) · [Controller counts](controls.csv)

**Question** · Must arithmetic modular sufficiency preserve opposite-arrow correlations to $o(1/n)$ precision after an interaction?

**Computation** · Sufficiency depends on the family of states the observer must recover. With each original arrow marked, an arithmetic conditional expectation fixes the entire marked matrix block. This gives zero error on the original arrows. The same expectation can lose three quarters of the correlation carried through a reversible interaction. The existing definition imposes no vanishing error requirement for this second experiment.

## The arithmetic example

**Computation** · At $n=2m$ records retain the sign and condition on balance. After one known loss identify the $d=\binom{2m-1}{m}$ logical words on $q=2m-1$ survivors. Put $v=w_2 E_2=|1\rangle\langle0|$, $L_{ij}=v_i v_j^*$ and use normalized trace on the logical weight. The [previous study](../reference/bhi-06.pdf) derives

$$
\Delta(T)=1-\frac{1}{m(m-1)}\sum_{i\ne j}
 \operatorname{Re}\operatorname{tr}_d[L_{ij}^* T^*(L_{ij})],
\qquad
1-F_e(I/d,T)\le\frac n4\Delta(T).
$$

**Computation** · Use independent arithmetic pointers. Conditional on the 2-adic unit part being $1\bmod 8$, apply the sign $Z$ on the data. The event has probability $1/4$ under both laws. The reference-preserving unit average fixes all bare data and rational pointer arrows. On transported matrices its effective channel multiplies each site coherence by $g=1/2$. Each opposite arrow uses two sites. Thus $\Delta(T)=3/4$ at every size. The operation is consistent before conditioning. It has the dyadic linear inverse allowed by ATG, which fails positivity. See pages 2–4 and [Foundations 51](../../atg/forgetting/atg-forgetting.pdf).

## Three computations from BHI-06

### 1 · Which transported states would be sufficient?

**Computation** · The faithful perturbation of [Foundations 24, page 10](../../atg/sufficiency/atg-sufficiency.pdf) with empty residue list supplies $\gamma=t_1t_2\simeq0.114817$. On two selected sites the conditioned trace density is $I+\gamma^2(L_{ij}+L_{ji})$. A relative quarter period supplies the other quadrature. Single-arm perturbations disappear on this weight.

**Computation** · Let $T$ be a unital trace-preserving channel and use natural logarithms. For a trace expectation $T^*T=T$. For a general channel the trace transpose $T^*$ corrects a possible change of frame. The entropy estimates on pages 5–9 distinguish three guarantees.

| Transported test on the logical weight | Conclusion |
| --- | --- |
| Exact sufficiency against trace for real tests on a connected set of pairs | **Computation** · $T^*T$ fixes every matrix unit. The odd survivor length matters. |
| Mean entropy loss $o(1/n)$ for both quadratures over all pairs | **Computation** · Equivalent to $\Delta(T^*T)=o(1/n)$ at fixed perturbation strength. |
| Mean entropy loss $o(1/n)$ for just the real parts | **Computation** · Corrected entanglement fidelity tends to one. A partial flip channel has real loss of order $1/n^2$ with full corrected deficit of order $1/n$. |

**Computation** · There is a stronger result for one family of channels on the full records. Suppose the channels preserve both laws, commute with permutations, and commute with deletion of any site on every input before conditioning. The coefficient multiplying each matrix entry at Hamming distance $2j$ on a weight is then a real number $c_j$ independent of system size. In particular $\Delta=1-c_1$.

**Computation** · Repeat the perturbation on every survivor, with no separate phase settings. Condition on the marked weight to obtain $\omega_q(x,y)=\gamma^{d_H(x,y)}/d$. Let $\mathcal L_q$ be its entropy gain under $T_q$, equivalently the loss of relative entropy against the trace. Pages 10–12 and 26–27 give the finite lower bound and exact rate

$$
\mathcal L_q\ \ge\ \frac{m(m-1)}{2q}\gamma^4(1-c_1),\qquad
\lim_{q\to\infty}\frac{\mathcal L_q}{q}
=\sum_{j\ge1}\frac{\gamma^{2j}(1-c_j)}{2j(2j-1)}
\ \ge\ \frac{\gamma^2}{2}(1-c_1).
$$

**Computation** · Vanishing loss per survivor even along a subsequence forces exact preservation of every fixed-weight matrix at every size. A size-dependent channel can evade the conclusion. The arithmetic pointer example violates the transported entropy hypothesis while passing the original static tests.

**Computation** · At $n=32$ and $g=1/2$ the single-pair loss is about $0.00004205$ nats. The all-arm loss is about $0.01737681$ nats. The rate in the limit is about $0.00495725$ nats per survivor. The calculator groups the $300{,}540{,}195$ eigenvalues using 16 incidence levels. The CSV uses $g=1/2$ for the pointer and $p=2/n$ for the partial flip.

### 2 · Independent readings versus separability

**Computation** · Pages 13–20 allow any finite local measurements, one stochastic binary report and an input-independent shared setting. If the largest conditional entanglement infidelity after one known loss tends to zero, then some full equatorial parity has vanishing wrong-report probability on the ideal balanced ensemble. The separable cylinder construction in BHI-06 cannot have this implementation. Proper marginal constraints are unnecessary here.

**Computation** · For equatorial readings the bound is $e\le3\epsilon+2\epsilon^2$ with $\epsilon=\max_i(1-F_i)$. The proof for general local meters gives uniform convergence. A numerical modulus for that case remains open. The conclusion allows phases and label exchange and concerns an ensemble average.

### 3 · The cost of control

**Computation** · Pages 21–25 give $\sum_e s_e\ge N^2/[4(c+1)]$ for a mobile register of charge range $c$ on $N=n-2$ sites. Each $s_e$ counts the minimum original input coordinates that determine one wire's current. Independent classical predictors computing at most $b$ wires per batch need total worst-case query budgets at least $N^2/[4b(c+1)]$. A controller can share information between visits, so this leaves linear autonomous visits open.

**Computation** · For four active sites a classical permutation controller with a unit charge bit needs exactly one additional neutral bit. With the sign phase the one-bit construction takes 89 visits, and a two-bit construction takes 24. For general sizes a three-input commutator reduces the exact algebraic-gate upper bound from $O(N^6)$ to $O(N^{5.7865})$. The CSV counts calls for the padded trees. Padding can make the binary program cheaper at individual sizes.

## Reproduction

**Theorem** · For data processing and the transpose recovery see [Hayden, Jozsa, Petz and Winter, Eq. (7), Theorem 3 and Eq. (8)](https://arxiv.org/abs/quant-ph/0304007). For the comparison use [Arithmetic tensor geometry, Definition 5.1 and Lemma 5.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex). The prefix construction is in [BHI-05, pages 8–11](../selection/bhi-05.pdf). The study links to the primary texts used in the derivations.

**Computation** · Open [sufficiency.html](sufficiency.html) locally. The calculator uses Python 3.10 or later and the 19 checks also use NumPy. The tests include small direct matrices, nonprojective local measurements and current balance at every visit. They check examples and identities independently of the asymptotic proofs.

~~~sh
python3 sufficiency.py --n 32 --g 0.5
python3 sufficiency.py --table | diff - bounds.csv
python3 sufficiency.py --controls | diff - controls.csv
OPENBLAS_NUM_THREADS=1 python3 -B check_sufficiency.py
pdflatex -halt-on-error -interaction=nonstopmode bhi-07.tex
pdflatex -halt-on-error -interaction=nonstopmode bhi-07.tex
~~~

**Expectation** · These working results await independent review. They apply to the marked arithmetic records. No identification with a black-hole interior has been established. Page 29 ranks the next computations.
