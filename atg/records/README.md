# Can a finite record certify coherence?

[Research note 47](atg-records.pdf) · [Offline experiment](records.html) · [LaTeX source](atg-records.tex) · [Python calculator](records.py) · [Finite checks](check_records.py)

**A verified preparation can produce a one-bit certificate. The arithmetic output alone does not require one to be accessible.** There is a constructive test for a specified circuit and an obstruction to inferring the same information from any finite sequence of ordinary output measurements.

## What does the bit certify?

At one prime $p$, write the relative phase as $e^{i\theta}$ with $-\pi<\theta\le\pi$. For its symmetric law $\mu$, distinguish

$$
a_p=\mu(\{1\}),\qquad R_\mu(\delta)=\Pr(0<|\theta|<\delta).
$$

An exactly trivial phase contributes to the calibrated amplitude of [Note 46](../coherence/README.md). A very small nonzero phase can pass a short return test almost as often. If $B_n$ is the return probability for the equal superposition on a chain of length $n$, then

$$
0\le B_n-a_p\le R_\mu(\delta)+\frac{1}{n^2\sin^2(\delta/2)}.
$$

This is why an upper estimate on the **punctured** arc matters. It gives a lower estimate on $a_p$ and hence an upper estimate on coherence loss $1-a_p$. Each individual law has $R_\mu(\delta)\to0$. The question is whether the experiment can certify a useful rate.

| Information retained | What follows |
| --- | --- |
| Entire channel on the prime algebra | The largest uniform identity branch in completely positive order is $a_p\,\mathrm{id}$. The phase dilation realizes it with the projection onto the fixed vectors. |
| A recorded branch $S$ dominated by the channel | Check input-independent success $S(1)=b1$ and preservation of the marked generator at that scale. Theorem 4 reduces this to two exact equalities in the faithful arithmetic readout. Then $a_p\ge b$. |
| Finite output observations with fresh uses | Across the full class, a procedure with at most 5% risk of ever overstating $a_p$ has at most 5% chance of reporting **any** positive lower bound, even at the ideal channel. This includes adaptive stopping. |
| A specified pointer with an exact finite difference identity | Theorem 12 gives $a_p$, an angular bound and a return error of order $n^{-2}$ without a spectral gap or height cap. |

Finite **exact identities** differ from statistical readings. For instance, an exactly singular moment table determines the law. A measured table close to singular does not give that conclusion. A definition of a projection in a dilation also does not imply the laboratory kept the corresponding register.

## Three experiments

Open [records.html](records.html) locally in a browser.

1. **Near identity** uses the dyadic phase law of pages 10–15. At order 1,024 the eight-slot return is 0.994888, the identity weight is $1/1024$, and approximately 0.986612 lies at nonzero angles within 0.1 radians of zero. Increase the chain length at fixed order, then change the order at fixed length.
2. **Chain flags** uses the trace of the [arithmetic corner](../modular/README.md). With identity weight $1/8$ and a uniform remaining phase, the best success on a chain of length $n$ is $1/8+7/(8n)$. At three, the trace mean is about 0.999123. Very short chains dominate this number. The guarantee across all lengths is $1/8$.
3. **Pointer bit** uses two idle states and two occupied slots of a bilateral shift. Measuring whether the register is idle identifies a uniform identity branch of weight $1/2$. The remaining density extends all the way to the identity.

The obstruction in the first experiment survives [prime locality and dyadic comparison](../amplitude/README.md) and [replica compatibility](../compatibility/README.md). One can add the extra phase at a single prime while preserving these properties. Every fixed finite normal experiment converges to its original output distribution as the order grows, while the exact identity weight is divided by the order. Pages 11–14 explain the statistical conclusion and the criterion for a restricted class of laws.

## How to check a pointer

Let $U$ be the known unitary controlled by the prime exponent and $\xi$ its normalized initial pointer. Verify

$$
\xi=v+(I-U)y,\qquad Uv=v.
$$

The fixed projection sends $\xi$ to $v$. The difference term cancels when summed along consecutive powers. Consequently

$$
a_p=\|v\|^2,\qquad R_\mu(\delta)\le4\|y\|^2\sin^2(\delta/2),\qquad
0\le B_n-a_p\le4\|y\|^2/n^2.
$$

For a bilateral shift $Ue_j=e_{j+1}$ and finitely supported moving amplitudes $c_j$, a finite witness exists exactly when $\sum_j c_j=0$. Use their partial sums for $y$. In the displayed experiment the shift starts with $(e_0-e_1)/2$, so $y=e_0/2$. Direct integration gives $R_\mu(\delta)=(\delta-\sin\delta)/(2\pi)$. This uses a finite rule on a countable register. A sufficiently long cycle reproduces each fixed finite table.

## Reproduce the examples

Run with Python 3.10 or later. The calculator and tests use the standard library.

~~~sh
python3 records.py hidden --order 1024 --slots 8 --delta .1
python3 records.py hidden --order 1024 --slots 65536 --delta .1
python3 records.py chains --prime 3 --b 1/8 --length 8
python3 records.py pointer --slots 8 --delta .1
python3 records.py pointer --idle 1 1 --shift 1 2 -3
python3 records.py pointer --idle 1 --shift 1
python3 records.py confidence --trials 64 --hits 40 --epsilon .05
python3 check_records.py
~~~

The pointer command normalizes the supplied real rational amplitudes. It always gives a support bound for this shift model. The stronger bound appears when the moving amplitudes sum to zero. Custom examples need not satisfy every comparison or replica condition. The confidence command requires a verified uniform identity branch and a fixed number of independent trials. Its one-sided Hoeffding estimate cannot validate an unknown bit.

The calculator uses exact fractions for returns and floating point for angular integrals. The trace interval width measures the omitted arithmetic tail before rounding. The tests check the finite formulas, including the example by independent numerical integration. They do not verify the operator or limit proofs. The research note has not been independently peer reviewed.

Build with pdfLaTeX, Palatino and Helvetica. The included vector figure is sufficient for compilation. Regenerating it requires ReportLab.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-records.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-records.tex
~~~
