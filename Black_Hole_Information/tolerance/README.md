# BHI-12 · The sharp swap threshold

[Black_Hole_Information](../README.md) · [Previous study](../covariance/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-12.pdf) · [LaTeX](bhi-12.tex) · [Offline experiments](tolerance.html) · [Swap and sampling calculator](tolerance.py) · [Controller](blocks.py) · [Checks](check_tolerance.py)

**Question** · [BHI-11, page 26](../covariance/bhi-11.pdf#page=26) left a gap between $1/640$ and $1/2$ in the symmetry test. It also asked how many samples a collection of high-prime arrows needs and whether a charge-preserving controller can forget its intermediate word.

## 1 · The optimal limiting tolerance is one half

**Computation** · Work on the central slice of odd $q$. A single adèlic multiplier on the fixed pointer window supplies all randomness and has calibrated differential bounded by a fixed $C>0$. Use the diagonal block $G$ of the normalized Choi state and the normalized Johnson graph Laplacian $L$. Let $e=\operatorname{Tr}(LG)$ and let $a_{\rm swap}$ be the mean **half trace norm** of the change in $G$ over all transpositions. Measure the original Kraus rank $R$ before permutation averaging. Set $B_q=(\log q)(\log\log q)^2$ in natural logs and assume $\liminf qe\ge s>0$.

| Hypothesis | Consequence |
| --- | --- |
| $\log R=o(B_q)$ | $\liminf a_{\rm swap}/e\ge 1/2$ |
| One balanced sign mask mixed with the identity | $R=2$ and $a_{\rm swap}/e=\tfrac12\sqrt{1-q^{-2}}$ |
| $\limsup a_{\rm swap}/e\le 1/2-\delta$ for fixed $0<\delta\le 1/2$ | $\liminf (\log R)/B_q\ge s\delta/(2C^2)$ |

**Computation** · The example approaches the threshold from below. A strict inequality at a finite size cannot force a growing price. With a separate independent rational register, a fixed margin costs order $\delta B_q$ shared amplitude bits. [Pages 11–13](bhi-12.pdf#page=11) split the exchange energy between the single mask and a symmetric family to attain this order. If the measured signal is the return deficit $\Delta_{\rm ret}$, the corresponding sharp ratio is $1/4$ for subcritical log rank, $\liminf q\Delta_{\rm ret}>0$ and mean word error $o(1/q)$.

**Computation** · The proof bounds how much a simultaneous swap on two copies can undo the effect of swapping one copy. At high degrees [pages 3–6](bhi-12.pdf#page=3) use a four-outcome local measurement and the information bound $\log R$. At lower degrees [pages 7–10](bhi-12.pdf#page=7) count the modes inside each degree and use a single covering of the pointer to control the total error. [Finite ratios](swaps.csv) use ideal signs with $qe=1$. The calibrated construction rounds rotation parameters and protects the probe. The exact leading price coefficient and the full law for a shrinking $\delta_q$ remain open.

## 2 · A sample can choose its prime

**Computation** · In the passive binary test on [pages 14–18](bhi-12.pdf#page=14), name a menu before each independent draw from the window. Read the domain flags and compare along one defined arrow. For $M=2^j$ and $P=M(j+1)^2$, use $M\lceil p/M\rceil/p$ for each prime $P<p\le P^2$. Selecting the first eligible prime gives disjoint domains and operator norm one on the clean label input. Their union has mass tending to $1/2$. At depth 6 the [enumeration](menus.csv) gives mass 0.48226 for the union and 0.000308 for the first arrow, with 653,971 names fitting in 20 bits.

**Computation** · Distinguishing zero pointer error from error at least $\epsilon$ with risk at most $\alpha\le1/4$ takes order $\epsilon^{-2}\log(1/\alpha)$ draws with order $1/\epsilon$ address bits at fixed $C$. A matching lower bound includes a penalty for a small menu. The model counts failed draws and treats access to divisibility flags as free. The arithmetic cost of obtaining and clearing those flags remains open.

## 3 · Linear visits with sublinear live memory

**Computation** · For every even $n$, a fixed visit order complements each word of weight $n/2$ and fixes every other word. A single charge bit and all neutral memory return clean. [Pages 19–24](bhi-12.pdf#page=19) balance columns, keeping a short index for each encoded row. The inverse decoder on the complemented rows clears those indices. For any fixed integer $D\ge1$, the construction takes $O(Dn)$ visits and

$$
O_D\!\left(n^{(D+1)/(2D+1)}(\log n)^{D/(2D+1)}\right)
$$

**Computation** · This many live neutral bits is $O_\xi(n^{1/2+\xi})$ for any fixed $\xi>0$ by choosing $D$ sufficiently large. Neutral gates are unrestricted. The [budgets](memory.csv) are analytic upper bounds for the sparse construction. The small simulator uses a denser fixed list and replays all 65,536 inputs at 16 sites in 664 visits each with 33 neutral bits. These finite costs include cleanup and make no optimality claim.

## Reproduce the calculations

**Computation** · Use Python 3.10 or later from this directory, NumPy for the checks and pdfLaTeX for the study. Keep the sibling [stability module](../stability/stability.py) available for the window volume. The [explorer](tolerance.html) works offline.

~~~sh
python3 -B tolerance.py --q 33 --margin 0.15 --depth 5
python3 -B tolerance.py --table swaps
python3 -B tolerance.py --table menus
python3 -B blocks.py --word 1111000011110000 --fanout 2 --block 8
python3 -B blocks.py --table
OPENBLAS_NUM_THREADS=1 python3 -B check_tolerance.py
pdflatex -halt-on-error bhi-12.tex
pdflatex -halt-on-error bhi-12.tex
~~~

**Computation** · The calculator enumerates prime menus at depths 1 through 6. A trial count of `None` means that the bias estimate already exhausts the target accuracy. The depth-6 hit probability alone gives no small-error certificate. The checks cover the tables, small slice matrices and two-copy measurements, the prime domains, 502 quota systems and the fixed controller orders.

## Three computations to do next

1. **Question** · What price survives when $\delta_q$ tends to zero? **Expectation** · Optimize the two degree cutoffs to find the range of linear pricing. Failure could expose cheaper channels approaching the endpoint.
2. **Question** · Can reversible arithmetic selection cost only the address length? **Expectation** · Price all flags, labels and cleanup. A negative result would locate an additional control cost behind the sampling gain.
3. **Question** · Can linear visits beat square-root storage? **Expectation** · Test staggered encodings against the dimensions of allowed data spaces. A general negative result would make the storage obstruction independent of the chosen encoding.
