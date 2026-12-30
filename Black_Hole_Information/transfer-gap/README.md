# What a silent arithmetic detector preserves

[Study](transfer-gap.pdf) · [Source](transfer-gap.tex) · [Preceding study](../triality/triality.pdf) · [Conditional states](waiting.csv) · [Information](information.csv) · [Exact cancellations](resonance.csv)

Two tests of one interaction produce the same factor $4q-1$. Here $q$ is the probability that the pointer returns to its start on one attempt. The two tests use different states, and their exact symmetry conditions differ at finite coherence.

## What protects the peak?

Use the balanced position words and the phase comparison of the [original pivot](../triality/triality.pdf#page=13). A quiet operation preserves every word and has common probability $0<q<1$. With $x=|z|^2/(\alpha\delta)$ the pulse coherence and $n$ the number of words, the density is $\rho_{AB}=x^{|A\setminus B|}/n$.

| Hypothesis | Result |
| --- | --- |
| [Every original pivot expectation still exists](transfer-gap.pdf#page=3) | Independent local signs send $x$ to $tx$ for $0<t<1$. Even replicated expectations can coexist with strictly lower $\lambda_{\max}$. |
| [Each first partner has a local pair both immediately and after averaging over failures](transfer-gap.pdf#page=4) | For fresh identical attempts with the specified hit effects and nonzero hit coherences, the hidden silent vectors can only depend on one site. The argument allows orientation controls and complex vectors. |
| [Add compatibility with two original pivot centers](transfer-gap.pdf#page=8) | Both central commutators vanish only for scalar silence in this class. One original pivot may miss a record stored at that pivot. |
| [Test either time convention separately](transfer-gap.pdf#page=9) | Explicit Gram matrices pass one and fail the other. For ideal hits and full permutation symmetry the sharp sufficient order of product-state error is $o(x^2)$ at fixed $q$. |
| [Apply a calibrated second pulse](transfer-gap.pdf#page=14) | Perfect coherent return forces scalar silence if each hit has a fixed amplitude and a word-independent memory. A hidden pivot bit common to every branch defeats the uncalibrated return test. |

## What the same pointer predicts

On six records there are three valid partners per word. With the five [signed shifts](../silence/shifts.csv), $U=aI+b\sum_j D_{hj}\otimes L_j$, $a^2=q$ and $a^2+3b^2=1$. Keep the signs of this interaction fixed across input words.

- [One public readout](transfer-gap.pdf#page=11) transfers $(1-q)\log_2(5/3)$ bits about a uniform word. Conditional silence leaves the full state unchanged.
- [Two coherent applications with a reflection](transfer-gap.pdf#page=12) implement conjugation by the word's unit octonion. The exact bilinear multiplication error is $2\sqrt{1-q}|4q-1|$. With nonzero transfer, $q=1/4$ is the unique value giving an automorphism. It has order three.
- [Discarding one outcome](transfer-gap.pdf#page=15) gives the signed frequency defect $2(q+2)(4q-1)x^2+O(x^3)$ on the eight-dimensional pivot observable space. At equal amplitudes the signed residual is $-71x^3/4+O(x^4)$. The least operator norm correction to a derivation, allowing any isometric identification, is $71x^3/12+O(x^4)$.
- [Exact cancellation preserving the three directions](transfer-gap.pdf#page=18) requires $q_*(x)>1/4$ at every finite $0<x<1$. A second branch reverses two rotations. [A signed hit](transfer-gap.pdf#page=21) changes the reduced correction even when the classical information, flagged phase costs and pointer multiplication error are unchanged.

The preparation by itself has a quadratic defect. The detector can change it. Neither the mathematical compatibility tests nor the sign convention constitute an established choice of physical dynamics.

## Reproduce

Use a writable copy with the original shift table at the sibling path shown above. The study archive also includes copies of the [clock](../generation/generation.pdf), [detector](../silence/silence.pdf) and [triality](../triality/triality.pdf) notes used in the proofs. Run here with assertions enabled.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in rigidity centers waiting readout conjugation echo resonance information
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode transfer-gap.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode transfer-gap.tex
~~~

Reference environment used Python 3.12.14, NumPy 2.3.5, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. Font fallback and library versions can affect figures and the last digits of numerical tests.

| Check | Products |
| --- | --- |
| [Complex rectangles and 168 activity choices](rigidity.py) | [Log](rigidity.txt), [partitions](partitions.csv), [one-site leaks](site.csv) |
| [Two original centers](centers.py) | [Log](centers.txt), [commutator tests](overlap.csv) |
| [Waiting histories and stability](waiting.py) | [Log](waiting.txt), [first-pair errors](waiting.csv) |
| [Two exact density matrices on 20 words](readout.py) | [Log](readout.txt), [signed spectra](spectrum.csv) |
| [Eight units, ten triples and all products](conjugation.py) | [Log](conjugation.txt), [conjugation](conjugation.csv) |
| [Coherent return with four memories](echo.py) | [Log](echo.txt), [return tests](echo.csv) |
| [Exact sign certificates and rational bisection](resonance.py) | [Log](resonance.txt), [both branches](resonance.csv) |
| [Phase and word information](information.py) | [Log](information.txt), [90 comparisons](information.csv) |
| [Vector figures](figures.py) | [Four words](rectangle.pdf), [zero sets](crossing.pdf), [orders](orders.pdf) |

The symbolic identities and the analytic proofs cover the stated parameter intervals. The numerical experiments illustrate the estimates on finite samples.
