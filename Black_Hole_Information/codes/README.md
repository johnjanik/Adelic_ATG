# BHI-02 · Which codes does the modular clock select?

[Black_Hole_Information](../README.md) · [BHI-01](../bhi-01.pdf) · [Foundations](../../Foundations/README.md)

[Study](bhi-02.pdf) · [LaTeX](bhi-02.tex) · [Offline experiment](codes.html) · [Calculator](codes.py) · [Checks](check_codes.py) · [Data](rates.csv)

**Question** · Can the same noncommuting operators work on every vector of a growing code selected by Adelic ATG?

**Computation** · In the marked doubling experiment, yes for a specified spectral projection and access to the joint surviving records. No such selection follows from conditioning a consistent permutation-symmetric preparation on total occupation alone. Pages 13–14 prove this obstruction with just one extra replica.

## Construction and tests

**Computation** · In the two-level block of [Foundations 21, p. 4](../../atg/entropy/atg-entropy.pdf), average the simultaneous flip of $n=2m$ records over one common modular period. The result $G_n=FS$ complements all bits on the weight-$m$ shell $S$ and vanishes elsewhere. Its two sign projections are $(S\pm G_n)/2$. Each has dimension $\binom{n}{n/2}/2$.

**Theorem** · [Alber et al.](https://arxiv.org/abs/quant-ph/0103042) give the complementary pairs as a detected-jump code. The quantum erasure test uses [Knill and Laflamme, Theorem 3.2](https://arxiv.org/abs/quant-ph/9604034). [Caves, Fuchs and Schack, Eq. (3.15)](https://arxiv.org/abs/quant-ph/0104088) give the representation of infinitely exchangeable preparations. The finite extension proof on p. 13 uses a direct comparison of two omitted sites.

| Pages | Result |
| --- | --- |
| 2–5 | **Computation** · Both signs recover the full logical matrix algebra after any one known loss, with zero error on superpositions. Two swaps have commutator norm $\sqrt 3$. A transfer across a vector instead reverses products and can leave the code. |
| 6–8 | **Computation** · The signs are the only largest permutation-invariant codes of this kind in the balanced shell. A reversible dyadic filter on site one changes the optimal adjoint-compatible error at site three from zero to $3/5$. |
| 9–10 | **Computation** · The sharp asymptotic arithmetic relative entropy cost under permutation symmetry is $\frac12\log(9/8)$ nats per conditioned record. A chosen cyclic order permits a zero rate. |
| 11–12 | **Computation** · A global parity constraint can populate either code while all proper marginals remain arithmetic products. The periodic product preparation has conditional sign bias $3^{-n}$. |
| 13–14 | **Computation** · With one extra symmetric replica, a fully correctable conditional support is one-dimensional. At half filling, vanishing uniform error leads to the same conclusion. High probability of entering a correctable symmetric code forces vanishing entropy per record. |
| 15–16 | **Computation** · For every possible erased pair, the common exact algebra is scalar on each sign code. Two noncommuting unitaries can still have vanishing error on every fixed word. Certain growing powers have error approaching one. |
| 17–18 | **Question** · Can one recover an entire factor uniformly, implement the representatives at bounded cost or protect a subsystem of a consistent source? |

**Expectation** · The construction leaves open which collective tests are physically accessible and which logical observables describe a black-hole interior. It concerns a finite record model inside the arithmetic corner. It assumes no gravitational dynamics.

## Reproduce the calculations

**Computation** · Open [codes.html](codes.html) locally. The four tabs compare source consistency, a filter before one loss, entropy rates and the failure of uniformity for long products. All calculations run offline. Keep the other files in the same folder for local links.

**Computation** · Run the commands below from this directory. The calculator uses Python 3.10 or later and the standard library. The eleven matrix and data checks also use NumPy. The combined calculator takes multiples of six so the balanced, cyclic and triple examples can use the same size. The sign codes themselves exist at every positive even size.

~~~sh
python3 codes.py --records 12 --lost 2 --amplitude 2
python3 codes.py --table | diff - rates.csv
OPENBLAS_NUM_THREADS=1 python3 -B check_codes.py
pdflatex -halt-on-error -interaction=nonstopmode bhi-02.tex
pdflatex -halt-on-error -interaction=nonstopmode bhi-02.tex
~~~

**Computation** · Page references use the linked 18-page manuscript. The reconstruction errors are operator norms of the vector equations on the whole code. The preparation distances use half the trace norm. Entropy costs use natural logarithms. Rates in bits use base two. Finite checks illustrate the arguments. The manuscript has not been independently peer reviewed.
