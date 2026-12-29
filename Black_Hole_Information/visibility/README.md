# BHI-14 · What the physical probe sees

[Black_Hole_Information](../README.md) · [Previous study](../margins/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-14.pdf) · [LaTeX](bhi-14.tex) · [Offline experiments](visibility.html) · [Calculator](visibility.py) · [Checks](check_visibility.py)

**Question** · [BHI-13, page 28](../margins/bhi-13.pdf#page=28) asked whether an improvement of order $1/q$ can remain invisible to the physical probe at bounded shared price, whether a prime can be selected with fewer reads, and whether the charge controller can combine linear visits with polylogarithmic space.

## 1 · What price hides the improvement?

**Computation** · For the exact mixtures of product signs used in BHI-13, bounded shared price forces a positive lower limit for the total entropy gain. A fixed number of modified signs can hide the gain with bounded Kraus rank and exponentially small word error. The full rational implementation of that example costs order $\log q$ shared bits. The unrestricted bounded-price problem is open.

**Computation** · [Page 2](bhi-14.pdf#page=2) fixes the central slice of odd $q$, a single pointer with differential cap $C$, and an independent finite rational register for pricing the whole reversible amplitude. With exchange energy $e$, mean transposition error $a_{\rm swap}$, return deficit $\Delta_{\rm ret}$ and word error $\eta$, require

$$
qe,\ q\Delta_{\rm ret}\ge s,\qquad
b=q\left(\frac12-\frac{a_{\rm swap}}{e}\right)\ge c,\qquad
\eta=o(1/q)
$$

for fixed $C,s,c>0$. Invisibility means $\chi=S(T\omega)-S(\omega)\to0$ in total nats on the [physical probe](../stability/bhi-09.pdf#page=9). A deterministic unitary always has zero entropy gain. It also gives zero return deficit.

| Hypotheses | Computation |
| --- | --- |
| [Every exact word channel in the random unitary model](bhi-14.pdf#page=3) | $\chi\ge g_\gamma(1-\operatorname{Tr}G^2)$ with $g_\gamma=\gamma^4/(1+\sqrt 2)^2$. Here $G$ is the normalized diagonal Gram matrix and $\gamma=1/(24V^2)$ is fixed by the window volume $V$. |
| [Mixtures of $m$ product signs](bhi-14.pdf#page=6) | $\liminf\chi\ge cs g_\gamma/(5m)$ for fixed $m$ distinct signs modulo complements. Any such mixture with $\chi\to0$ needs Kraus rank at least a constant times $\min(q,1/\chi)$. |
| [Coherent combinations in a fixed sign span](bhi-14.pdf#page=12) | The same obstruction to invisibility holds with exact words. For imperfect words invisibility requires $\liminf\eta\sum_{j=0}^{r-1}\binom qj>0$, with $r=\lfloor 2^{\mathsf c}\rfloor$ at shared price $\mathsf c$ bits. |
| [Protected signs](bhi-14.pdf#page=16) | A modification on the small incidence subspace carrying almost all the probe mass separates the probe from the uniform word test. The price is between $\log_2 q-O(1)$ and $O(\log q)$ for the constructed family. |

**Computation** · [Pages 8–10](bhi-14.pdf#page=8) give a sharper tradeoff within exact mixtures of product signs. With no price limit, the least gain is $(s/2+o(1))(\log q)/q$. One randomized measurement of disjoint exchange pairs separates the dominant sign from all distant alternatives. The return test forces at least $(s/2-o(1))/q$ probability on those alternatives. The matching construction assigns the exchange energy to a dominant mask of fixed size, adds a rare balanced sign for return, and uses weak singleton signs to lower the swap ratio.

**Computation** · For any vanishing entropy budget $h$ with $\liminf qh/\log q>s/2$, both minimum log rank and minimum shared price are $\log_2(1/h)+O(1)$ bits. The [finite experiments](probe.csv) on [page 11](bhi-14.pdf#page=11) illustrate the kernel bound for the earlier identity-based mixture. The asymptotic result uses a separate argument.

**Question** · Can an arbitrary bounded-price amplitude escape? The estimate for coherent signs requires a fixed span. The two-term reflection on [page 17](bhi-14.pdf#page=17) shows why bounded price alone fails to imply that approximation. Even within the span, the original $o(1/q)$ word error need not make the support bound effective at higher cut ranks.

## 2 · Which prime reads count?

**Computation** · [Pages 18–23](bhi-14.pdf#page=18) use one draw conditional on the common strip. Read divisibility in the band $P<p\le P^2$, $P=2^j(j+1)^2$. Report a verified hit or skip. At any fixed target success $0<\rho<1/2$, put $Y=P^{1/(1-\rho)}$. The optimal worst-case budgets are

$$
Q_{\rm raw}=\Theta_\rho(Y/\log P),\qquad
Q_{\rm index}=\Theta_\rho(\sqrt{Y/\log P}).
$$

**Computation** · The indexed bound grants a coherent query as a primitive. Building a fresh index through named local reads still costs at least the raw order. The split search has a rational amplitude with shared price $O((\log P)^2)$, counting rejected candidates. A fixed number of blocks gives $O(\log P)$ price with arbitrarily small fixed slack in the query exponent. Certifying absence on every input needs at least half as many queries as there are primes.

**Computation** · At depth six the [access table](access.csv) has 653,971 primes. The probability of a hit on the strip is 0.49917. A single padded block certifies success at least 0.34633 in 636 indexed calls and twelve blocks give at least 0.48795 in 1,649 calls, to the displayed precision. Verification is included. The binary comparison with the unknown multiplier is still an oracle.

## 3 · Balance at different times

**Computation** · [Pages 24–28](bhi-14.pdf#page=24) allow different balance times on separate branches. A fixed-order reversible controller has one charge bit, polylogarithmic neutral storage and unrestricted neutral gates. Suppose it balances the blocks of a nested partition at prescribed times nondecreasing down each branch, with error at most a fixed constant below one half per block on the maximally mixed balanced input. Leaf sizes and parent-to-child size ratios are at most polylogarithmic. The optimal number of visits in this class is

$$
\Theta(n\log n/\log\log n).
$$

**Computation** · Pull each balance test back to a common starting time. Order the untouched sets by deadline. Their relative entropy costs telescope, so only a few disjoint blocks can miss a visit. Repeating the count on disjoint intervals for each site gives the lower bound. The [prefix controller](../margins/prefix.py) attains the order with exact intermediate balance. The [regular trees](nested.csv) use integer recurrences. The final complement alone has yet to imply any such deadlines.

## Reproduce the calculations

**Computation** · From this directory use Python 3.10 or later, NumPy and pdfLaTeX. Keep the sibling [margins](../margins/README.md), [tolerance](../tolerance/README.md) and [stability](../stability/README.md) directories in place. The [explorer](visibility.html) embeds all three tables and works offline.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B visibility.py --q 9 --r 3 --beta 0.05 --j 5
python3 -B visibility.py --table probe
python3 -B visibility.py --table access
python3 -B visibility.py --table nested
python3 -B check_visibility.py
pdflatex -halt-on-error bhi-14.tex
pdflatex -halt-on-error bhi-14.tex
~~~

**Computation** · The tests compare the pair measurement to the conditioned product law, evaluate the probe kernel in every degree at small sizes, and audit sign collisions, leakage, protected projections and support counts. They verify 700 indexed search patterns, 80 classical schedules, 24 coherent examples and the three tables. The finite tests exercise the formulas. The manuscript gives the limiting arguments and assumptions.

## Three computations to do next

1. **Question** · Can the finite sign span be removed for exact words? **Expectation** · Start with a control qubit and two arbitrary product phases. A bounded-price example would resolve invisibility positively. A general obstruction would leave concentration of word errors as the possible escape.
2. **Question** · Can the optimal indexed query order keep logarithmic shared price? **Expectation** · Account for every retained outcome of overlapping searches. A lower bound above logarithmic would separate the two resource optima.
3. **Question** · Does a one-charge complement force intermediate weight predictions? **Expectation** · Allow small lists of predicted weights in place of exact balance. A schedule with no informative predictions would identify a limit of the entropy argument.
