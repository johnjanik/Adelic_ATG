# Ambient clocks and arithmetic conditioning

Adelic ATG · Research note 36

[Read the note](atg-conditioning.pdf) · [Open the experiments locally](conditioning.html) · [LaTeX source](atg-conditioning.tex) · [Calculator](conditioning.py) · [Finite checks](check_conditioning.py) · [Series](../README.md)

Can the ambient geometry force the [conditional modular test of Note 35](../recovery/atg-recovery.pdf) without requiring a prescribed action on rational dilation arrows?

**There is a conditional rigidity theorem and an obstruction to deriving its premises from the shell.** For $s\ge 2$ complete records, let $r$ be the real vector and $x$ the finite vector. Write $c(x)=\prod_p p^{\min_i v_p(x_i)}$ for their finite content, a positive rational almost everywhere.

## One question on adèle classes

The logarithmic ATG height is $\log(\|r\|_2/c(x))$. Its first doubling band asks whether

$$
c(x)\le \|r\|_2<2c(x).
$$

The product formula makes the answer invariant under simultaneous multiplication by any nonzero rational. This single question carries no instruction about how to transport a wave along a rational arrow.

Under the shell and Fourier hypotheses of [Note 32](../windows/atg-windows.pdf), the following are equivalent.

1. For every arithmetic event invariant under finite integral changes of frame, the tilted flow of Note 35 preserves the position algebra at time $\pi/\ln 2$.
2. The labelled dyadic clock cuts $|r_i|<2^k$ and the positive-chamber bit remain measurable from input position, and waves supported in the height band remain there.
3. The same coarse real tests remain position measurements, and the pulled-back band projection commutes with the additive characters of the diagonal rational vectors.
4. After the shell permutation and constant phase are removed, the operation acts only on the finite variables and preserves every content sector.

The clock cuts belong to the additive cover. The sign test can be combined with the band. Allowing the two chambers related by global reversal makes this combined event descend to the full rational quotient and yields stability for globally even arithmetic events.

## Why a single band works

The coarse real clock projections, the positive chamber and their Fourier images generate all real operators. Adjoining the band projection gives an algebra whose center is exactly the finite content algebra. The support proof uses the fact that changing content from $c$ to $d$ shifts the interval of allowed logarithmic radii by $\log_2(d/c)$.

| Test | Result |
| --- | --- |
| A unit wave uniform in logarithmic radius moves from $c$ to $d$ | Lost fraction $\min(1,\lvert\log_2(d/c)\rvert)$ |
| Change from 100 to 101 | About 1.44% average loss, up to 100% for a boundary packet |
| Two four-cell waves with identical position law | Band probabilities 1 and 0 after a reversible Fourier operation |
| Nonlinear sign at two | All modular tests pass, yet a Fourier pairing changes from 1 to 3 modulo four |

The counterexample on pages 12–13 commutes with every integral change of frame and every joint self-dual resolution cut. It fixes the measured shell and all real clocks. Thus the existence of the height measurement by itself does not force a given implementation to respect it.

## Run the experiments

Open `conditioning.html` locally. All four experiments work offline. The calculator uses Python 3.10 or later and the standard library. The checks also need NumPy.

```sh
python3 conditioning.py band 1/2 1/4
python3 conditioning.py band 100 101
python3 conditioning.py packet
python3 conditioning.py packet --angle 90 --reference 0.25
python3 conditioning.py arrow 4
python3 conditioning.py arrow 8 --x 1 0 --y 3 3
python3 check_conditioning.py
```

The checks use integer matrices on 256 cells for the exchange, Fourier commutation, changes of frame and resolution cuts. They also test the modular matrix element numerically, enumerate the chamber choices in two and three variables and verify the nonlinear permutations through modulus 32. The general proofs have not been independently peer reviewed.

## Build the note

The [band diagram](band.pdf) is included. To regenerate it, run `python3 band.py` with ReportLab installed. Build the manuscript with pdfLaTeX.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-conditioning.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-conditioning.tex
```
