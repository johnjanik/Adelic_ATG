# Which pointer records certify coherence?

[Research note 48](atg-pointer.pdf) · [Offline experiment](pointer.html) · [LaTeX source](atg-pointer.tex) · [Python calculator](pointer.py) · [Finite checks](check_pointer.py)

A reversible preparation keeps an extra arithmetic record, the pointer. Can we read that record and know that the operation transmitted the input exactly, with the same chance of success for every input?

**The specified reversible operation determines a largest such projection. Its probability can be zero.** A separate issue is whether the decision can be made from finitely many digits of the original record.

## Recovering the projection

Use the marked prime arrow $V=W_p$ and all positions on the stationary pair. Let $\alpha$ pull observables back through the device and let $\beta=\alpha^{-1}$. Assume the reduced operation is the phase average of [Note 47](../records/README.md) and the joint operation preserves the faithful product state $\omega\otimes\varphi$ of data and pointer.

For $r=VV^*$ form the relative action $C=\beta(V\otimes1)(V^*\otimes1)$ on its range. Then

$$
K=\frac{(\omega\otimes\mathrm{id})(C)}{\omega(r)},\qquad
P_{\rm ptr}=\mathbf 1_{\{0\}}(1-\operatorname{Re}K).
$$

Theorem 2 shows that precisely the effects $0\le F\le P_{\rm ptr}$ give an exact identity branch of probability $\varphi(F)$. In the arithmetic factor with its modular state this projection is a position event. It selects pointer values at which almost every occurrence of the marked arrow has relative phase one. Without preservation of the product state, input independence of the acceptance probability needs a separate check.

If $\beta(V\otimes1)=V\otimes U$ for a single pointer unitary, the projection is the spectral projection of $U$ at one. It recovers the full identity weight $a$ of the reduced channel. The common unitary condition is equivalent to $\varphi(K^*K)=1$. This is a sufficient condition for full recovery. The visible example below attains full recovery by another route.

## Three realizations at two

All three reversible operations fix positions, preserve the trace and the arithmetic state, and give the same phase law with weight $1/4$ at one and the remaining $3/4$ uniform on the circle. The table gives the best probability of certifying exact transmission uniformly across chains.

| Rule for the pointer digits | All pointer effects | Decisions using finitely many digits |
| --- | ---: | ---: |
| Reserve the word 00 for the identity | 1/4 | 1/4 |
| Draw a fresh biased sign at each valuation | 0 | 0 |
| Reveal the first negative sign progressively | 1/4 | 0 |

- **Try two steps.** Compare the steps from 1 to 2 and from 3 to 4 in the first arm's valuation. Using a shared pointer gives mean sign product $1/4$ for the visible rule and $1/16$ for the hidden rule. Fresh pointers give $1/16$ for both. All reduced operations with fresh independent pointers coincide at every replica count.
- **Try six digits.** The visible and progressive rules have the same entire sign law. In both, 19 of 64 words give four positive signs. In the visible rule 16 words already certify transmission. In the progressive rule none does. Accepting the 19 candidates in the progressive rule gives conditional error $3/19$.
- **Try a longer chain.** The hidden rule gives exact probability $(3/4)^n+(1/4)^n$ on a known chain of length $n$. This tends to zero. The obstruction persists with arbitrarily high reduced identity weight by changing the bias.
- **Delay the change.** For any chosen initial segment, a reversible rule can agree there with the visible one and still have zero accessible weight. Pages 16–17 prove a limit on uniform finite testing of an unknown device, including access to the inverse.

## Reproduce the examples

Download the HTML file and open it locally. The calculator and checks use only the Python 3.10+ standard library. Run these commands from this directory.

~~~sh
python3 pointer.py chain --bits 2 --length 8
python3 pointer.py chain --bits 4 --length 16
python3 pointer.py steps --bits 2 --gap 2
python3 pointer.py digits --signs 4 --grid
python3 pointer.py delay --cutoff 6
python3 check_pointer.py
~~~

The vector [figure](curves.pdf) is included. To regenerate it use [curves.py](curves.py) with ReportLab. The note builds with pdfLaTeX.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-pointer.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-pointer.tex
~~~

The checks cover finite examples and exact identities. The general arguments have not been independently peer reviewed. The accessible algebra is part of the experiment. Allowing an external purification or a decoder acting jointly on the data would change the question.
