# Do opposite arithmetic steps cancel?

[Research note 49](atg-cancellation.pdf) · [Offline experiment](cancellation.html) · [LaTeX source](atg-cancellation.tex) · [Python calculator](cancellation.py) · [Finite checks](check_cancellation.py)

**The modular frequencies cancel. The pointer phases can still depend on the two positions.** Reversing the same edge gives the identity on its source. Two independent records can follow edges on different arithmetic orbits while using the same pointer.

## A finite counterexample

A record is a stationary pair of arms. The product of their two local units at a prime is unchanged by every reciprocal rational dilation. At two, read three fair bits of this product after removing its fixed low digit. This gives eight equal classes without adding a new system. The test is finite at each fixed valuation.

On every record use the same three pointer bits. Give the step a minus sign precisely when the pointer word equals the record class. The resulting reversible operation preserves the trace, the arithmetic state, positions, modular time and rational graph supports. The reduced maps work at every replica count.

| Experiment | Mean phase product |
| --- | ---: |
| Same class, shared pointer | 1 |
| Different classes, shared pointer | 1/2 |
| Independent classes, shared pointer | 9/16 |
| Independent classes, fresh pointers | 9/16 |

The last two means coincide. Selecting the same class on both records distinguishes them. In the [offline experiment](cancellation.html) reduce the number of classes from eight to one. The identity weight of the one-record channel stays at $7/8$, while the exact pointer flag increases from zero to $7/8$.

## The cancellation criterion

Write $V=W_p$ for the prime step and $B=V^*\otimes V$ for the opposite steps. Under the shared position convention of [Note 48](../pointer/README.md), the pair multiplier is the Gram kernel

$$
G(x,y)=\int \overline{c(x,t)}c(y,t)\,d\varphi(t).
$$

If the actual shared operation sends $B$ into the line spanned by $B$, it fixes $B$. In particular, a constant kernel must be one. Projecting to that line after the operation can discard the evidence of failure. Theorem 1 handles the null diagonal of the diffuse position space.

The counterexample uses the grouped prime sites of [Note 45](../amplitude/README.md). The signs cost zero entry height and the opposite-graph average costs at most one bit per copy. With the two records at separate sites the displayed conversion would take a rank-one input to rank eight. Page 8 explains the extra hypothesis this comparison requires.

## Three more experiments

- **Sharp bounds, pages 9–11.** Fix the one-record phase law with first moment $m$ and identity weight $a$. For a flag weight $b<1$ the shared mean $J$ satisfies $J\ge b+|m-b|^2/(1-b)$. Every point below one and above or on that curve with $0\le b\le a$ is attainable in the measurable model. At $J=1$ the flag is exactly $a$.
- **Balanced tests, pages 12–14.** Two devices agree on all averaged data graphs of total rational label one at every replica count. Their exact pointer probabilities are $1/16$ and zero. In the uniform phase example, three forward arrows on distinct classes read out the difference directly.
- **Precision, pages 15–17.** Increase the number of classes that select independent signs from a shared pointer. The output approaches the fresh average in mean square at each fixed replica count. Position conditioning still detects perfect cancellation on the matching classes.

## Reproduce the calculations

Open the downloaded HTML locally. The following commands use Python 3.10+ and its standard library. Run them from this directory.

~~~sh
python3 cancellation.py words --matrix
python3 cancellation.py words --class-bits 0
python3 cancellation.py range --law sign --atom 7/8 --pointer 1/2 --constant 1/2
python3 cancellation.py neutral 2 -1 -1 --circle
python3 cancellation.py neutral 1 1 1 --circle
python3 cancellation.py resolution --class-bits 8
python3 check_cancellation.py
~~~

The [figure](curves.pdf) is included. To regenerate it use [curves.py](curves.py) with ReportLab. The manuscript builds with pdfLaTeX.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-cancellation.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-cancellation.tex
~~~

The checks verify finite examples, counts and identities. The general arguments have not been independently peer reviewed. The shared experiment holds the pointer position fixed. Requiring the entire pointer factor to evolve identically after adding another record forces deterministic phases in this model.
