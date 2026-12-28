# Can a preparation supply its own reference?

[Research note 54](atg-reference.pdf) · [Offline experiment](reference.html) · [Calculator](reference.py) · [Finite checks](check_reference.py) · [All notes](../README.md)

**Yes for the class-dependent sign in [Note 53](../phase-cost/README.md).** Apply the same midpoint phase to all four arms of every trial. Lower the fourth depth at both endpoints of the earlier example by $\log 2$. This identifies an unchanged partner of equal arithmetic measure, keeping all finite coordinates and the pointer action fixed. Three arm reversals become four. A shared sign produces a correlation of $+u^2$ before the intervention and $-u^2$ afterwards. With independent resets both correlations vanish.

This locates a reference in the given experiment. No input trial number is preferred. Other admissible interactions can prevent any reference from carrying the missing orientation.

## Which part is intrinsic?

For the specified position phase $S$, the algebra fixed pointwise is $\mathcal R=\mathcal C\cap\{S\}'$. Its trace expectation is $E_S(A)=(A+SAS)/2$. For the full all-rational source and identical position-fixing phase actions, Theorem 4 shows

$$
E_S(A_z)=E_S(A_t)\quad\Longleftrightarrow\quad
A_t\in\{A_z,SA_zS\}.
$$

Thus the fixed observations determine the conditional stationary density up to at most one binary orientation. Multiplication of rational steps is essential in the proof. Finite-coordinate controls independent of the real depths rule out the second possibility for distinct densities. A fair hidden application of the tested phase realizes the ambiguity if dependence on depth is allowed.

## What rate survives?

Take the original four-copy coefficients and the class-dependent device of Note 53. Let $J$ be the phase cost with the pointer visible. Every trial receives the phase. The numbers below concern the whole stationary preparation.

| Implementation | Limiting reduced relative entropy per trial |
| --- | --- |
| One hidden sign reused across the batch | Between $0.9999998 J$ and $J$ |
| Independently reset hidden signs | At least $0.5 J$ and below $0.50000002 J$ |

The proof keeps all changing edges at two in disjoint path measurements and reads isolated unchanged pairs as references. It bounds all remaining marks analytically. Equality with the full quantum rate is open. In the selected two-vertex sector on page 6 the sign measurement is lossless and the reused sign restores the exact sector rate.

| Pages | Question |
| --- | --- |
| 2–6 | Where is the unchanged partner and how does the shared sign appear in a correlation? |
| 7–10 | How far do unchanged observations determine the conditional density? |
| 11–14 | When does learning the sign still leave an entropy deficit? |
| 15–20 | How close to the full joint rate can the original device get? |
| 21–22 | How many usable reference outcomes would it take to estimate one weak sign? |

The number of independent trial slots, access to an entire orbit measurement, and persistence of a common sign are distinct matters. The result supplies no zero-cost ATG implementation of arbitrary spectral measurements. The general mathematical arguments have not been independently peer reviewed.

## Reproduce the calculations

Download [reference.html](reference.html) and open locally. The four panels compare a pair with its unchanged partner, finite batches with random observed types, alternative pointer orientations and bounds for estimating a common sign. Larger example amplitudes make the two-level effects visible.

The calculator uses the Python standard library. The certificate checks the inequalities of page 20 with rational arithmetic. Run it with assertions enabled. The other commands report floating-point values.

~~~sh
python3 reference.py arithmetic
python3 reference.py certificate
python3 reference.py sector --trials 64 --amplitude 1/4
python3 reference.py sector --trials 64 --fraction 1
python3 reference.py competition --delta 1/8
python3 reference.py counts --error 1/100
~~~

The checks use NumPy. ReportLab regenerates the included illustration. Use pdfLaTeX for the paper.

~~~sh
python3 check_reference.py
python3 reference-rates.py
pdflatex -halt-on-error atg-reference.tex
pdflatex -halt-on-error atg-reference.tex
~~~

The checks include direct enumeration of finite sign and type words, composition of marked changes, noncommuting path measurements and matrix mixtures. The computational examples complement the proofs in the paper.
