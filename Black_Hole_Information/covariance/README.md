# BHI-11 · How much symmetry protects the price?

[Black_Hole_Information](../README.md) · [Previous study](../resources/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-11.pdf) · [LaTeX](bhi-11.tex) · [Offline experiments](covariance.html) · [Calculator](covariance.py) · [Checks](check_covariance.py) · [Masks](masks.csv) · [Cutoffs](cutoffs.csv) · [Visit counts](orders.csv)

**Question** · [BHI-10, page 31](../resources/bhi-10.pdf#page=31) asked how much permutation symmetry is needed for the joint cost bound, whether many cheap rational arrows can replace one high arrow, and when a reversible controller can forget its decisions.

## 1 · How much symmetry is enough?

**Computation** · Work on the central slice of odd $q$ with one common adèlic multiplier, no further randomness, a fixed positive calibrated commutator cap, mean word error $o(1/q)$ and a return deficit bounded below by a positive multiple of $1/q$. Price a rational reversible implementation of the same reduced channel with one independent register site. Measure rank and price **before averaging over permutations**. Symmetrization can add Kraus operators.

**Computation** · Let $G$ be the diagonal block of the normalized Choi state, $L$ the normalized Johnson graph Laplacian, $K=L^{1/2}GL^{1/2}$ and $e=\operatorname{Tr}K$. The return deficit is at most $2e+4\eta$, where $\eta$ is the word error. Use ordinary trace distance on these blocks. For each of the following sufficient tests the least possible shared amplitude price still has order $B_q=\log q\,(\log\log q)^2$.

| Symmetry test | Sufficient precision | One-bit counterexample |
| --- | --- | --- |
| Distance from $G$ to its permutation average | At most $(1-\xi)e$ for fixed $\xi>0$ | Ratio to $e$ tends to 1 |
| Distance from $K$ to its permutation average | Same | Ratio to $e$ tends to 1 |
| Mean trace distance of $G$ under all transpositions | $o(1/q)$ | Order $1/q$ |
| Mean trace distance of $G$ under neighboring swaps | $o(1/q^2)$ | Order $1/q^2$ |

**Computation** · The first two statements follow by testing low-degree cell representatives and the high-degree support together on [pages 4–5](bhi-11.pdf#page=4). The transposition proof on [pages 10–12](bhi-11.pdf#page=10) estimates the low frequencies of simultaneous swaps on pairs of words. The powers are sharp. The best constant for the mean swap test is open.

**Computation** · Equality of scalar energy is automatic for every permutation average. An operator norm bound $d_q$ on the difference of either normalized matrix from its average has a different effect. For $q\Delta_{\rm ret}\ge1$ the minimum order is

$$
\Theta\!\left(1+\min\left\{B_q,\log^+\frac1{q d_q}\right\}\right).
$$

**Computation** · For fixed $a>1$, $d_q=q^{-a}$ gives order $\log q$. [Pages 7–9](bhi-11.pdf#page=7) distribute the small exceptional probability over many separated sign masks. A single mask on the first $(q-1)/2$ sites gives the one-bit example. Mix its sign with the identity at probability $\beta\sim1/q$. Word error is zero, total entropy gain vanishes, and $q\Delta_{\rm ret}\to2$. A continuous phase on the actual pointer and a rational rotation on one tracial bit realize the same reduced channel. [Page 24](bhi-11.pdf#page=24) computes finite trace ratios. The table uses $\beta=1/q$ and those ratios are independent of $\beta$.

## 2 · The prime cutoff survives unlimited lists

**Computation** · For a cutoff $B$ define $n_B(y)=\prod_{p\le B}p^{v_p(y_p)}$. Every positive rational whose numerator and denominator use only those primes preserves both $\lambda/n_B(y)$ and the odd residue $y_2/n_B(y)\bmod 8$ within the window. A unit rotation at two changes the residue. The smooth ramp in the first invariant on [page 14](bhi-11.pdf#page=14) gives a bounded-commutator phase invisible on every such arrow. A positive fraction of the head remains on its plateau uniformly in $B$.

**Computation** · For the uniform guarantee in [equation (8)](bhi-11.pdf#page=16), the optimum maximum logarithmic height is $\Theta_C(1/\epsilon)$ for any allowed list length at least one. The same order holds for the logarithm of the absolute error amplification, using a normalized weighted root mean square or maximum over whole-window errors. Even one measured prime must exceed $\exp(c_C/\epsilon)$. The previous lower exponent $2/3$ is unattainable. Conditional error on the rare domain of the single high arrow has bounded amplification. The cost of collecting those samples remains a separate question.

## 3 · Visits and live memory

**Computation** · The minimum is **22 visits at eight sites**. This covers the three-weight promise and the unsigned all-word task, with a fixed order, one binary charge, arbitrary coherent neutral memory and clean return. The previous [gate table](../resources/gates.csv) attains it. Merging consecutive repeats and prefixing identities reduces the exclusion to length 21.

| Stage | Orders remaining |
| --- | ---: |
| Full orders after both end tests and middle generation | 74,870,556 |
| Single-visit implications | 2,889,276 |
| Residual flows with propagation between words | 3,125 |
| Signed integer combinations of the original equations | 0 |

**Computation** · [Pages 17–20](bhi-11.pdf#page=17) explain the exhaustion, with both orientations retained at equal end lengths. [The enumerator](routes.cpp) generates the last 3,125 cases. [The independent verifier](certify.py) checks [the order list](survivors.txt) against [422 certificates](certificates.txt). It reconstructs all classes from partial word restrictions. For a weighted combination of equations $Az=b$ it checks $w^\top b>\sum_j\max(0,(w^\top A)_j)$ using integer arithmetic alone. Each order line contains a zero-based certificate index. Each certificate entry assigns a signed coefficient to row $182i+h$, counting visits and promised words from zero. Words are sorted by increasing integer with site zero the least significant bit.

**Computation** · On the displayed 22-visit route, [joint support propagation](joint.py) with one and two stored bits yields the same carrier orthogonality graphs. The lower bounds stay at two neutral states per charge on the promise and three for the full unsigned operation. The upper bound is 53. The exact memory minimum is unknown.

**Computation** · [Pages 22–23](bhi-11.pdf#page=22) give an asymptotic lower bound for a sparse greedy pass beginning with a perfect matching and obeying the stated expansion condition. Exponentially many balanced inputs can give the same intermediate data word. Preserving orthogonality costs $\Omega(n)$ live bits at this cut. A controller avoiding that intermediate word or using another order remains possible.

## Reproduction

**Computation** · From this directory use Python 3.10 or later. The calculator and certificate verifier use the standard library. The full finite checks also need NumPy and the BHI-10 and BHI-09 siblings. The interactive page is self-contained. The 26-page study uses the LaTeX setup of BHI-10.

~~~sh
python3 -B covariance.py --q 13 --B 32
python3 -B covariance.py --table masks
python3 -B covariance.py --table cutoffs
python3 -B certify.py
python3 -B joint.py
OPENBLAS_NUM_THREADS=1 python3 -B check_covariance.py
pdflatex -halt-on-error bhi-11.tex
pdflatex -halt-on-error bhi-11.tex
~~~

**Computation** · The quick checks include explicit finite spectra, a nondiagonal channel, transpositions, 30,632 exact smooth transports, a new-prime control, 256 circuit outputs and all 109,472 orders of cross edges on the three-pair path. The stored certificates verify only the final exclusions. To reproduce the preceding search use C++17 with the GNU standard library and assertions enabled. The search takes several minutes on one core. It reports counts on standard error and orders on standard output.

~~~sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra routes.cpp -o /tmp/bhi11-routes
/tmp/bhi11-routes > /tmp/bhi11-orders.txt
python3 -B certify.py /tmp/bhi11-orders.txt
~~~

**Computation** · Arguments 0 through 3 run the four disjoint left-excess cases separately. Concatenate their outputs before checking. The middle column in the counts table uses −1 to indicate the shared singleton. A numerical optimization suggested the signed combinations. The search and the verification use no numerical solver.

**Expectation** · These working results need independent review. The apparatus, accuracy of the symmetry tests, and controller model are hypotheses. The calculations do not derive a physical black-hole interior.

## Next computations in priority order

1. **Question** · What is the best mean swap constant? **Expectation** · Narrow the ratio interval $[1/640,1/2]$ for low-rank failures. An example below $1/2$ would rule out extremality of a single balanced mask.
2. **Question** · Can simultaneous observations reduce high-prime waiting time? **Expectation** · Give a sample and storage bound under an explicit observation model. A negative answer would establish a sampling obstruction there.
3. **Question** · Can another reversible encoding avoid large intermediate fibers? **Expectation** · Construct a sublinear-memory linear route or show the obstruction survives arbitrary orders. A general negative result would separate reversible access from sparse charge routing.
