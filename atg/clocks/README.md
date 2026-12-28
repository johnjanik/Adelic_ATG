# Do the two modular clocks agree?

[Research note 52](atg-clocks.pdf) · [Offline experiment](clocks.html) · [LaTeX source](atg-clocks.tex) · [Python calculator](clocks.py) · [Finite checks](check_clocks.py)

**Agreement is forced precisely on the positions unchanged by the marked opposite steps.** This is a statement about all shared position-controlled phase actions in [Note 51](../forgetting/README.md). For one fixed device the clocks may agree on more readings. Even the full one-record channel can leave different answers possible.

## One reading and two readings

Let $\Xi$ be the transported stationary probe, $\bar\xi$ its marginal and $F$ the trace average over the readable pointer. The clocks of the original arithmetic reference are preserved. Both tilted clocks give the same position law when each is sampled once in its own state. Comparing the operators asks for more.

$$
 F\big(\sigma_1^\Xi(d\otimes 1)\big)=\sigma_1^{\bar\xi}(d).
$$

For a position $d$ this holds for every allowed interaction exactly when $d$ commutes with each marked $\mathsf B_q=W_q^*\otimes W_q$. Then both clocks fix $d$ at all times. A bounded function of the sum of depths within a record is an example. At all rational marks these protected positions form the center of the stationary algebra.

In **Follow parity**, switch between a common sign and a sign indexed by the arithmetic class. They give identical one-record channels. On the two middle levels for different classes of two length-two chains, the class-dependent device at $\delta=1/4$ gives a joint flip probability of about 0.00391134 at time one. The reduced probability is zero. This is a conditional experiment. Theorem 4 proves detection by parity on the whole prime graph as well.

## One scalar can certify exact agreement

For the position phase $L=\exp(i\arctan u_1)$, compare the two modular correlations $C(s)=\omega(L^*\sigma_s^\omega(L))$ in the corresponding states. Each of the following is equivalent to lossless forgetting on this probe.

- The correlations agree at $s=-i/2$. A weighted integral over real times computes this overlap.
- The relative entropy of conjugation by $L$ survives erasure. This is equality of the initial slopes.
- The joint and reduced modular evolutions of $L$ agree at time one after applying $F$.

A conditional expectation onto the ordinary data preserving $\Xi$ would already force zero loss. The example shows why invoking such an expectation requires a separate argument.

## Returns at finite precision

Prepare the trace, measure the interval containing the first depth, evolve for one unit of the tilted modular clock and measure again. For both full rational probes of [Note 50](../sites/README.md) and [51](../forgetting/README.md), let $R_J,R_R$ be the limits of the two return probabilities as the intervals shrink and the depth cutoff increases. For $M$ the squared $L^2$ norm with respect to the trace of the density component removed by $F$, Theorem 5 gives

$$
 \frac{2}{5}M\le R_R-R_J\le \frac{8}{5}M.
$$

Every positive loss is therefore visible at some finite resolution. The interval experiment illustrates an isolated edge with a random grid offset. The precision experiment uses a uniform error bound for the full probe of Note 50. For width $1/8$ and cutoff $\log 32$, the 29 intervals suffice to certify a positive return gap if $M>1.493\times 10^{-11}$. This is a sufficient condition. It makes no estimate of the actual loss.

## Reproduce the experiments

Download and open the HTML locally. The calculator and checks require Python 3.10 or later with the standard library.

~~~sh
python3 clocks.py block
python3 clocks.py block --g 1 --time 1
python3 clocks.py reading --degrees 90 --g 1/2
python3 clocks.py integral --window 10
python3 clocks.py grid --mark 101/100 --width 1/50
python3 clocks.py precision --k 8 --n 32
python3 clocks.py constants --b 1/8
python3 check_clocks.py
~~~

The [vector figure](returns.pdf) is included. [Regenerating it](returns.py) requires ReportLab. Build the note with pdfLaTeX.

~~~sh
python3 returns.py
pdflatex -interaction=nonstopmode -halt-on-error atg-clocks.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-clocks.tex
~~~

The checks cover signs, spectral correlations, numerical integration, matrix examples with several edges and depth tails. They do not verify the general operator-algebraic proofs, which have not been independently peer reviewed. The results concern the phase interactions above. No conclusion about all quantum couplings or spacetime dynamics follows.
