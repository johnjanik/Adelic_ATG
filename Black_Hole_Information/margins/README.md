# BHI-13 · Inside the shrinking margin

[Black_Hole_Information](../README.md) · [Previous study](../tolerance/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-13.pdf) · [LaTeX](bhi-13.tex) · [Offline experiments](margins.html) · [Masks and selectors](margins.py) · [Prefix controller](prefix.py) · [Checks](check_margins.py)

**Question** · [BHI-12, page 26](../tolerance/bhi-12.pdf#page=26) asked what happens at a shrinking margin below one half, how much reversible arithmetic selection costs, and whether linear visits can beat square-root storage.

## 1 · The price of a shrinking margin

**Computation** · On the central slice of odd $q$, use the mean half trace norm $a_{\rm swap}$ under transpositions of the diagonal block of the normalized Choi state, exchange energy $e$ and original Kraus rank $R$. Work before averaging. On [page 2](bhi-13.pdf#page=2) a single pointer supplies all randomness, its calibrated differential is at most $C$, $qe$ and $q\Delta_{\rm ret}$ are at least $s$, and word error is $o(1/q)$. Fix $C,s>0$ and require $a_{\rm swap}/e\le1/2-\delta_q$ for nonnegative $\delta_q\to0$.

**Computation** · The least log rank and the least shared amplitude price with an independent rational register both have order

$$
\Theta_{C,s}\!\left(1+\log(1+q\delta_q)+\delta_q\log q\,(\log\log q)^2\right).
$$

| Margin regime | Consequence |
| --- | --- |
| $q\delta_q=O(1)$ | Bounded price suffices. A fixed number of singleton signs can improve the ratio by order $1/q$. |
| $q\delta_q\to\infty$ and $\delta_q(\log\log q)^2\to0$ | The minimum price in bits is asymptotic to $\log_2(q\delta_q)$. |
| $\delta_q(\log\log q)^2\to a$ with $0<a<\infty$ | The lower limit of $\log R/\log q$ is at least $\lceil sa/(2C^2)\rceil$. |
| $\delta_q(\log\log q)^2\to\infty$ | The arithmetic term dominates. The lower limit of $\log R/(\delta_q\log q\,(\log\log q)^2)$ is at least $s/(2C^2)$. |

**Computation** · The finite inequality $q\delta_q\le32768R$ uses two estimates. [Pages 4–7](bhi-13.pdf#page=4) integrate a tilted projection over complex directions in four dimensions to control losses of entire degrees. [Pages 8–10](bhi-13.pdf#page=8) fit a two-spin test on part of the sites, then evaluate it on the others. [Pages 11–12](bhi-13.pdf#page=11) use one covering of the arithmetic window. The constant 32768 is an upper estimate. [Pages 13–16](bhi-13.pdf#page=13) construct the matching order. The [finite mask table](masks.csv) gives a guaranteed gap for ideal signs.

**Question** · What if the total entropy gain on the physical probe must also vanish? For $q\delta_q\to\infty$ the same order is achievable. For bounded $q\delta_q$, arbitrarily slowly growing price suffices. A bounded price under that extra condition remains open in general.

## 2 · A first-divisor record

**Computation** · Use the first residue at each prime, preserving its original Haar law and generating ring $\mathbb Z[1/p]$. Keep the address separate. [Pages 17–20](bhi-13.pdf#page=17) count all the input and output legs of the reversible selector on the common strip.

| Operation on $L$ primes | Shared amplitude bits |
| --- | ---: |
| Clean address, or the optimal full addition completion | $\log_2(1+L)$ |
| Ordered transpositions on all initial addresses, with a restored flag | $\log_2(1+L(L+1)/2)$ |
| Conjugation by a bank of initially arbitrary flags, separated from the digits | At least $L$ |

**Computation** · A restored temporary bit can still influence the answer. The four-gate construction on page 18 cancels that influence. Tagged finite rectangle routing of the arithmetic arrows also costs order $\log L$ at the specified resolutions. The binary phase comparison remains an oracle.

**Computation** · At depth 6 the [menu table](scan.csv) gives hit probability 0.48226 for a first-divisor scan and about 0.00000102 for a uniform random prime. At the depth needed for precision $\epsilon$, the passive alarm takes order $\epsilon^{-2}\log(1/\alpha)/\pi_*$ independent draws including misses, where $\pi_*$ is the rule's conditional hit probability on the strip. Even early stopping needs order $L$ predicate reads there. [Page 21](bhi-13.pdf#page=21) separates this local work from shared rank and alarm statistics.

## 3 · Streaming prefixes

**Computation** · [Pages 22–27](bhi-13.pdf#page=22) complement every balanced word and fix all other inputs with a single charge bit and clean return. A short list of signed prefix transfers balances columns of even lengths differing by at most two. Performing all active transfers row by row gives the same stopping positions as completing each transfer in sequence. The inverse on complemented columns clears the saved records.

**Computation** · At fixed depth $D$ the order uses $O(Dn)$ visits and $O_D(n^{1/(D+1)}\log n)$ neutral bits. Thus any fixed exponent $\xi>0$ is attainable in $O_\xi(n)$ visits and $O_\xi(n^\xi)$ bits. The [budgets](storage.csv) allow arbitrary neutral gates. A dense small circuit replays all 65,536 words at 16 sites in 352 visits each with 48 neutral bits. Its 12,870 balanced strings also agree with the independent serial computation. The asymptotic visit count uses the sparse lists of [BHI-10](../resources/bhi-10.pdf#page=28).

## Reproduce the calculations

**Computation** · Use Python 3.10 or later here, with NumPy for the checks and pdfLaTeX for the study. Keep the sibling [tolerance](../tolerance/README.md) and [stability](../stability/README.md) modules in place. The [explorer](margins.html) works offline.

~~~sh
python3 -B margins.py --q 101 --r 6 --beta 0.05 --depth 6
python3 -B margins.py --table masks
python3 -B margins.py --table scan
python3 -B prefix.py --word 1111111100000000 --fanout 3
python3 -B prefix.py --table
OPENBLAS_NUM_THREADS=1 python3 -B check_margins.py
pdflatex -halt-on-error bhi-13.tex
pdflatex -halt-on-error bhi-13.tex
~~~

## Three computations to do next

1. **Question** · Can bounded price also hide entropy at $\delta_q=c/q$? **Expectation** · Bound the entropy gain at fixed product rank. Failure of bounded price would separate the two visibility requirements.
2. **Question** · Can one keep the sampling gain using fewer local reads? **Expectation** · Compare indexed and coherent access including preparation. A negative result would locate the remaining cost in the scan.
3. **Question** · Can linear visits coexist with polylogarithmic memory? **Expectation** · Try sharing visits across levels. A negative result would constrain how the visit constant depends on the storage exponent.
