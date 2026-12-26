# Fourier duality and common translations

[Note 31](atg-duality.pdf) · [LaTeX source](atg-duality.tex) · [Offline experiments](duality.html) · [Calculator](duality.py) · [Finite checks](check_duality.py) · [Series index](../README.md)

**Additive Fourier self-duality alone leaves the common translation test undecided for a given implementation.** In the simultaneous shift algebra of [Note 29](../graph/atg-graph.pdf), a reversible sign at three preserves the measured heights and the stabilized Fourier action. Its two output records can change from different to equal modulo three when one is added to both seeds.

There is also a counterexample with Fourier acting directly on the data and seed. On the integral finite labels the compressed Fourier kernel is constant. Every Haar-preserving family of changes of labels with fixed real coordinates admits a Fourier-commuting unitary extension preserving the first shell. This second extension makes no assumption of a new Dirac operator on the records.

## How to recover the missing condition

Let $P$ observe the first shell of all $s$ records in the additive representation and let $P_q$ be the entire position window dilated by $q$. For $q=a/b$ in lowest terms, the compressed operator

$$
P\mathcal F^* P_q \mathcal F P
$$

has nonzero kernel almost everywhere exactly where the labels agree modulo $b$. The proof uses the product formula and the annihilator of the integral finite adèles.

Assume the same Fourier-commuting unitary implements the modular map on the shell and takes the tested windows to projections commuting with the finite characters of integral translations. It may move the windows. The resulting common translation invariance of output agreement and the modular shift domains recover the input congruences.

* With at least two fields, a family of these tests suffices universally exactly when its reduced denominators contain unbounded powers of every prime. The scales $1+1/n!$ for $n\ge2$ suffice.
* For a modular diagonal map admitting a Fourier extension, [Note 30](../filtration/atg-filtration.pdf)’s common translation criterion is equivalent to the existence of such an extension fixing all rational windows. A nonlinear fair sign at two survives.
* Preserving the entire rational shift arrows from the shell, even up to phases, forces an orthogonal linear transformation. This precludes a genuinely randomized unit average.

## Reproduce the examples

Open [duality.html](duality.html) in a browser. All three experiments work offline. The Python examples use the standard library on Python 3.10 or later.

```sh
python3 duality.py window 12 3
python3 duality.py probe 4 3 2
python3 duality.py probe 721 720 2
python3 duality.py digits 3 3
python3 duality.py sign
python3 check_duality.py
```

The first command compares the character sum in a group of order 144 with its residue projector. The probes show the probability of the kernel support and a lower bound for the real factor. The digits command exhibits a missing resolution. The sign command computes the exact probability $788/9477$ that a common Haar translation changes agreement modulo three for the measurable one-seed sign. This statistic concerns residue agreement.

The checks construct a Fourier-commuting unitary in dimension 81 and verify failure at the intermediate window. They also test character sums, digit changes, pairing-preserving permutations, the two-seed binary law and the ternary defect. Finite calculations illustrate the infinite arguments. The proofs have not been independently peer reviewed.

## Build the manuscript

The vector figure [sources.pdf](sources.pdf) is included. Regenerating it with [sources.py](sources.py) requires ReportLab. Run pdfLaTeX twice from this directory.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-duality.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-duality.tex
```
