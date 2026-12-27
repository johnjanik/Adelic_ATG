# Locality and compatible preparations

[Research note 44](atg-compatibility.pdf) · [Offline experiment](compatible.html) · [Source](atg-compatibility.tex) · [Python calculator](compatible.py) · [Finite checks](check_compatible.py)

**The arithmetic local net permits compatible preparations and leaves other preparations possible.** A local test can respect interval inclusions and act trivially on disjoint intervals while failing the third-copy test. The distinction remains even if the limiting operation is required to preserve all interval algebras, the vacuum and the half-line modular groups.

## Two kinds of consistency

Restricting one state to a smaller interval compares algebras in the same net. Compatibility across replicas asks for permutation-equivariant channels obeying

$$
T_{n+1}(X\otimes 1)=T_n(X)\otimes 1.
$$

This says that an unused copy cannot affect the old outputs. Page 3 constructs two preparations inside any nonempty interval of [the chiral net](../emergence/README.md). Both give identical one-arm maps. Using opposite displacements on two copies would force a negative expectation for a square on three.

## An arithmetic test at three

Apply a common Haar character to the two arms and an independent relative phase with an inversion-symmetric law. On the stationary arrows $W_q=w_q\otimes w_{1/q}$ of [Note 42](../preparation/README.md), consider the following two multipliers.

| Label | Compatible operation | Incompatible operation |
| --- | ---: | ---: |
| Outside the powers of three | 1/8 | 1/8 |
| Even power of three | 1 | 1 |
| Odd power of three | 3/4 | −3/4 |

Both preserve positions, the two reference products and the mixed readout. At three, a six-slot probe would give $-1/8$ for a square if the negative operation extended to three arms. Its exact distance from compatible pair channels is $3/4$ in both the ordinary and completely bounded map norms.

Odd powers of three have vanishing weight in each compact band of the normalized heat packets. Both operations induce **the same limiting channel** in matrix elements of fluctuation words. On a Weyl operator it is

$$
\mathcal L_a(\mathsf W(\xi))=
\exp\left[-(1-a^2)\|\xi\|^2/2\right]\mathsf W(a\xi),\qquad a=1/8.
$$

This includes the noise of the channel. Applying the operation to the generator before exponentiation gives a different observable.

## The sharp guarantee

For a **fixed** arithmetic phase average of Eq. (4), suppose the induced limiting operation maps one more half-line $M_c$ into itself for some $c>0$. Theorem 9 proves that the response has to be a constant $a$ between zero and one.

- For $a\ge 1/2$ the microscopic pair map always admits a compatible family. At the endpoint, draw a single relative phase and independently choose between it and the identity on each replica. Apply one common Haar phase as well.
- For $0<a<1/2$ compatible and incompatible pair maps can give the same local operation. The worst possible distance to compatibility at amplitude $a$ is $1-2a$.
- Preserving one nontrivial local Weyl unitary as a unitary forces $a=1$. The microscopic map in this class is then simultaneous modular averaging.

The threshold concerns field amplitude before rescaling. It gives a sufficient guarantee for the stated class. An individual channel can extend below the threshold.

## Can a compatible preparation carry a signal?

Page 16 uses one fixed probe and a compatible family. Recovering the fields from its pair density takes filters with growing gain. Page 17 varies the probe at order $N^{-1/4}$, producing a coherent displacement in the mixed readout of $N$ independent pairs. For each fixed $N$, the compatible preparation extends to arbitrarily many arms. The two uses of replication have distinct meanings.

The continuous sector lives in the selected fluctuation representation. The original arithmetic clock is still recurrent. Neither the net axioms nor the comparison principles so far establish the half-amplitude lower bound or zero ATG cost for the readout.

## Try the experiments

Open [compatible.html](compatible.html) offline or use Python 3.10 or later. The calculator and checks use only the standard library.

~~~sh
python3 compatible.py arms --n 3 --a 1/8 --b=-3/4
python3 compatible.py arms --n 3 --a 1/8 --b 3/4
python3 compatible.py arms --n 11 --a 1/2 --b 0
python3 compatible.py band --L 40
python3 compatible.py field --a 1/2 --norm2 1
python3 check_compatible.py
~~~

In the replica test, switch the sign at three while keeping the amplitude fixed. In the band test, growing from 81 to 729 labels takes the difference from $1/6$ to $1/18$. In the local field test the unit-vector threshold for the output norm is $e^{-3/8}$.

The checks enumerate signs through 12 replicas, evaluate finite phase moments, count overlaps in the variance witness, construct exact rational bands and compare a commuting fluctuation example with its Gaussian limit. The proofs have not been independently peer reviewed.

To rebuild, use pdfLaTeX with Palatino and Helvetica. The vector figure is included. Redrawing it uses ReportLab.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-compatibility.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-compatibility.tex
~~~
