# When can the shared pointer be forgotten?

[Research note 51](atg-forgetting.pdf) · [Offline experiment](forgetting.html) · [LaTeX source](atg-forgetting.tex) · [Python calculator](forgetting.py) · [Finite checks](check_forgetting.py)

**Sufficiency for the original arithmetic observations allows a positive loss.** The clock test from [Note 24](../sufficiency/README.md) already supplies a way to detect it. Take four independent copies, restrict to the stationary observables and carry that experiment through the interaction. Requiring the original data algebra to remain sufficient after this transport is the extra condition.

## Which experiment?

Two records have four arms in total. The surviving moving graphs have labels $(q^{-1},q,q,q^{-1})$. A perturbation on any three arms, leaving the fourth at its arithmetic reference, loses every moving term under stationary restriction. The four copies of the original clock test give coefficients $\gamma_q^4$ on every opposite graph. These test exactly the same lossless condition as the probe of [Note 50](../sites/README.md).

The ordinary and transported algebras each suffice for their own experiment. They can differ. In the eight-word example even the genuine arithmetic expectation averaging only pointer units preserves the bare rational arrows and both reference laws while losing marked information. Keeping the odd residue modulo 16 on the pointer restores the missing observation.

## One modular time

Let $F$ forget the readable pointer, $\Xi$ be the transported probe state, $\bar\xi$ its data marginal and $L=\exp(i\arctan u_1)$ a bounded function of the first depth. For the probe strengths in the note, zero loss is equivalent to

$$
 F\big(\sigma_1^\Xi(L\otimes 1)\big)=\sigma_1^{\bar\xi}(L).
$$

It suffices that the left side is unitary. At one prime the sign of the valuation parity works too. The choice of time one keeps the logarithmic phase injective. The unchanged reference clock alone cannot detect the obstruction.

## Two commuting expectations can lose a graph

On each graph the two expectations project onto lines of overlap $v$. Their commutator norm is $v\sqrt{1-v^2}$. Thus they commute when the lines are perpendicular as well as when they coincide. Perpendicular lines erase the signal completely.

The parity example at two has commuting expectations at every replica count. Its version with a Haar phase has identity mass $1/2$ and no other atom. Its one-step mean is nonzero. On chains of length two at strength $1/4$ the entropy loss is about 0.00043431 nats.

## The sharp threshold

Suppose the one-step phase law is the same at almost every endpoint and has no atoms away from one. Assume the expectations commute exactly on all balanced step graphs through $N$ opposite pairs. Then the following bound on the identity mass $a$ forces cancellation.

$$
 a\ge \frac12+\frac{1}{2(N+1)}.
$$

In the [experiment](forgetting.html), compare three and four pairs at 60%. With three pairs, a continuous remainder built using a Fejér kernel of length 12 gives a counterexample. Four pairs force cancellation. At exactly half, even all replica counts can fail. Pages 17–19 explain why a small error on a fixed number of tests gives a different conclusion from a uniform bound over every count.

## Reproduce the calculations

Open the downloaded HTML locally. Run the following commands with Python 3.10 or later in this directory. The calculator and checks use the standard library.

~~~sh
python3 forgetting.py probe parity
python3 forgetting.py probe parity --experiment static
python3 forgetting.py probe eight --delta 3/8
python3 forgetting.py lines 0
python3 forgetting.py threshold --mass 3/5 --pairs 3
python3 forgetting.py threshold --mass 3/5 --pairs 4
python3 forgetting.py finite --mass 3/5 --pairs 4 --length 1024
python3 forgetting.py uniform --mass 3/5 --error 1/8
python3 check_forgetting.py
~~~

The [threshold figure](threshold.pdf) is included. Regenerate it with [threshold.py](threshold.py) and ReportLab if needed. The manuscript builds with pdfLaTeX.

~~~sh
python3 threshold.py
pdflatex -interaction=nonstopmode -halt-on-error atg-forgetting.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-forgetting.tex
~~~

The checks compare finite graphs, projection matrices, modular rotations, Fourier moments and approximation bounds. The general operator-algebraic arguments have not been independently peer reviewed. No intrinsic mass bound, commutation requirement or spacetime law is assumed to follow from modular sufficiency.
