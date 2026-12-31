# Can finite measurements detect circulation?

[Manuscript, 19 pages](finite-delay.pdf) · [LaTeX](finite-delay.tex) · [Previous question](../orbit-sum/orbit-sum.pdf#page=24) · [Research index](../README.md)

**Yes.** After the first finite position measurement, one extra bit identifying a subset of the final high outcomes gives a provably signed probability difference. If all high outcomes are pooled, independent numerical evidence supports the same sign. The two results have different guarantees.

## One clock experiment

Round $x_1,x_3$ upwards to dyadic endpoints with $n$ bits per coordinate, and compute $h_n=(V/Z)^2/(x_{1,n}x_{3,n})$. At eight bits put $i=\lceil256x_1\rceil$, $j=\lceil256x_3\rceil$.

1. Prepare either $+s$ or $-s$ at the same magnitude. Copy just the bit $P_n=[h_n<1]$ into a blank meter and ignore it. At eight bits this is $ij>25351$. Leave the original positions coherent within each side.
2. Wait the same positive modular delay $t$ under each preparation's continuing clock.
3. Read $Q_n=[h_n\ge3/2]$, given by $ij\le16900$ at eight bits. Optionally keep a [second final bit](finite-delay.pdf#page=6) $T\le Q_n$ using three real intervals and residue tests through prime 23. Record zero on every other trial.

For $A=T$ or $Q_n$, let $\Delta_A=p_A(t;s)-p_A(t;-s)$. The following statements use $998\le s\le1002$, $0<t\le1/2$ and every integer $n\ge8$ as well as the exact limit. The interval contains a [statistically located positive calibration crossing](../orbit-sum/orbit-sum.pdf#page=14). Uniqueness remains open.

| Readout | Result for $\Delta_A/(2t)$ | Evidence |
| --- | --- | --- |
| High outcome with the specified tag | Below $-2.7\times10^{-14}$ | [Deterministic theorem](finite-delay.pdf#page=6) using four strongly coupled positions and [all possible additional positions](finite-delay.pdf#page=8). The same result holds for a local first cut $x_1\le9/16$. |
| All high outcomes pooled | Between $-3.36\times10^{-9}$ and $-0.67\times10^{-9}$ | [Simultaneous statistical bounds](finite-delay.pdf#page=17) from 100 million proposals under the [validation design](design.md). |
| All high outcomes at $s=1000,t=1/2$ | Eight-bit estimate $-2.3434\times10^{-9}$, exact-cut estimate $-2.4963\times10^{-9}$ | [Point estimates and sampling errors](bounds.csv). Here the rate equals the probability difference. |

At zero delay the probability difference vanishes. Its normalized limit is the initial slope. The statistical sampling risk is below 0.00025 under the ideal independent model. Floating-point and pseudorandom implementation are checked separately. The tag proof is unconditional and uses no conditioning on a successful detection. It does not establish the sign after pooling.

## Price and access

At unit separation with a local output bit, the [shared amplitude cost](finite-delay.pdf#page=10) for each comparator is the base-two logarithm of its distinct row count. Separate calls at eight bits cost $\log_2 121+\log_2 129$ or about 13.93 bits per trial. The tag adds one shared bit. Using just the local first cut and the tag requires one shared bit. The tag uses eight real bits per arm and finite residue labels of at most 32, 5 and 63 bits respectively.

These prices cover reversible finite gates under the repository's site convention. Address access, prepared inputs, blank meters and the clock are supplied. [Repetition estimates](finite-delay.pdf#page=18) explain why a finite gate price can coexist with a very small signal.

## Reproduce the calculation

The reference build used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, GCC 14.2 with C++17, ReportLab 4.4.9, Liberation Sans and pdfLaTeX. Work from this directory, with Python assertions enabled. Last digits can vary across systems.

For just the deterministic proofs and costs, use the standard library.

~~~sh
set -eu
d=$(mktemp -d)
python3 -B certificate.py > "$d/certificate.log"
cmp "$d/certificate.log" certificate.txt
python3 -B price.py > "$d/price.log"
cmp "$d/price.log" price.txt
~~~

The [certificate](certificate.py) recomputes the rational [grid](core.csv), leakage charge and [signed bounds](certificate.txt). The [price calculation](price.py) tests the two reversible gates and saves [ranks](prices.csv) and [repetition estimates](price.txt).

For a short statistical check, run `python3 -B response.py` using the saved [block moments](moments.csv). The full independent validation is regenerated as follows.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
python3 -B draw.py "$d"
python3 -B response.py "$d" > "$d/response.log"
cmp "$d/response.log" response.txt
python3 -B checks.py "$d" > "$d/checks.log"
cmp "$d/checks.log" checks.txt
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error finite-delay.tex
pdflatex -no-shell-escape -halt-on-error finite-delay.tex
~~~

- [Sampling](draw.py) and [rational pair proposals](pairs.cpp) generate the [validation counts](trials.csv). The [pilot](pilot/bounds.csv) was used to choose the starting precision. A variable-length mask replaced a storage limit encountered on the first run. Repeating the same seeds reproduced the pilot bounds.
- [Propagation and envelopes](response.py) evaluate the odd contrast throughout both continuous intervals and across all dyadic refinements. [Log](response.txt)
- [Independent checks](checks.py) integrate the two-domain mass, compare direct exponentials with the spectral formula, and test a four-position list without a middle label. [Log](checks.txt)
- [Vector figures](figures.py) show [contrasts](readout.pdf), [positions](levels.pdf), [corrections](budget.pdf) and [gate prices](price.pdf).

Keep the repository layout. The programs reuse [orbit.cpp](../orbit-sum/orbit.cpp), [couplings.cpp](../orbit-sum/couplings.cpp), [circulation.py](../modular-current/circulation.py), [energy.py](../phase-memory/energy.py), [resources.py](../resonant-trigger/resources.py), [source.py](../local-flip/source.py) and [arithmetic.py](../direction/arithmetic.py).
