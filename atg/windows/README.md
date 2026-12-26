# Rational windows without dilation arrows

[Note 32](atg-windows.pdf) · [LaTeX source](atg-windows.tex) · [Interactive experiments](windows.html) · [Calculator](windows.py) · [Finite checks](check_windows.py) · [Series index](../README.md)

**A classical output law on the ambient records can force every rational position window while allowing nonlinear arithmetic averaging.** A law specified only on the first shell leaves this conclusion open.

## What is assumed and what follows

Take at least two fields, including the seeds. Use the trace and arithmetic state on the simultaneous modular algebra of [Note 29](../graph/atg-graph.pdf). As in [Note 31](../duality/atg-duality.pdf), the same scalar unitary on all additive records commutes with Fourier transformation, preserves the first shell and implements the modular change of position there.

Let $E_0$ average the finite position density over $\mathrm{GL}_s(\widehat{\mathbb Z})$, the changes of frame with zero local cost in both directions. The invariant measurements are functions of the real coordinates and the common rational content $c(x)=\prod_p p^{\min_i v_p(x_i)}$ almost everywhere. The finite part of the logarithmic vector height is $-\log c(x)$.

Under the stated hypotheses, each of the following conditions implies all the others.

* The joint law of real coordinates and finite height at the output depends only on input position probabilities.
* The single output statistic $\mathcal C(Uf)$ ignores the input phase for every ambient wavefunction, where $\mathcal C(f)=\int (E_0|f|^2)^2$.
* This statistic never increases from input to output, even if the comparison is required in only one direction.
* The unitary fixes the finite content measurements and permutes the real coordinates by a single coordinate permutation.

Consequently the implementation fixes each position projection onto $q(1/2,1)^s\times q\widehat{\mathbb Z}^{\,s}$ for positive rational $q$. The reciprocal measurements become annihilators under Fourier transformation. Their volumes and the Chinese remainder theorem force the exact balls. This condition still admits the fair sign at two. Preserving the corresponding dilation arrows up to phases would exclude it.

For the probability proof see pages 6–7, the first two steps on page 11, and pages 12–14. For the one-sided comparison see pages 8–11. Pages 19–22 explain why the calibrated resolution cuts recover shell geometry under a compatibility assumption yet leave room for different measurements outside the shell. The original assumptions do not force probability consistency on all ambient inputs.

## Reproduce the examples

Open [windows.html](windows.html) locally. All three experiments work offline. The calculator and checks use Python 3.10 or later and the standard library.

```sh
python3 windows.py phase 45 0
python3 windows.py phase 45 180
python3 windows.py ball 2 3 2
python3 windows.py ball 6 35 3
python3 windows.py sign 4
python3 check_windows.py
```

The phase examples mix two packets with fixed input probabilities. At a rotation of 45 degrees changing their relative phase moves the probability of the first packet from zero to one. The ball examples give the subgroup and its annihilator in the finite quotient. The sign calculation gives the reverse concentration gain $240/167$.

The tests enumerate subgroups, evaluate finite character sums, check the mass constraints and verify an eight-packet Fourier model. They also compute ternary conditional averages to eight digits. These checks illustrate the proofs, which have not been independently peer reviewed.

## Build the manuscript

The vector diagram [sources.pdf](sources.pdf) is included. Regenerating it with [sources.py](sources.py) requires ReportLab. Run pdfLaTeX twice from this directory.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-windows.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-windows.tex
```
