# A control inside the same pulse family

The successful [instrument](PROTOCOL.md) reads a calibrated pair of quadratures. Does the arithmetic modular structure force preservation of that information? Even if the entire source and reserve are granted, a modularly compatible choice of readout can lose it.

In the encoded transition basis let $Z=\mathrm{diag}(1,-1)$. Insert the conditional expectation

$$
\mathcal P(A)=\tfrac12(A+ZAZ)
$$

immediately before each projective readout. It preserves the trace and the **unperturbed** arithmetic state, commutes with modular evolution and respects independent repetition. Indeed $Z$ is diagonal in the modular eigenbasis. On the full block use the pairwise signs and extend by the identity on the unmatched space. The operation is local at the chosen grouped site and its superoperator keeps diagonal entries and zeros the off-diagonal ones. It has dyadic height zero there. Equivalently, forget the phase in each accepted logical qubit. No further arithmetic source records are needed. This is a permitted loss of information under those tests. It would fail a requirement of sufficiency for the displaced states themselves.

Since $\mathcal P(Y)=\mathcal P(-X)=0$, both output bits are fair after pinching. Conditional on completing the run, **all 576 delivered counts are independent binomials with parameters $N,1/2$ for every pulse**. Even the rounded source rotations give this result. The actual data interface sends only counts or a failure mark. Auxiliary herald counts, program settings and rejected states are private to the source. These could carry extra information if supplied. Exhaustion is already scored as a failure.

## A pair with certified separation

Let $g(t)=\exp(-(t+0.35)^2/(2\cdot1.10^2))-0.75\exp(-(t-1.15)^2/(2\cdot1.25^2))$. Take $f_0(v)=g(\log v)$ and $f_1(v)=g(\log v-0.40)$. Both lie in the declared parameter box. Their continuum spectra differ by a phase $e^{0.40ik}$. They are controls chosen after the primary experiment.

Write $p_{\ell i}=h_i\pi |f'_\ell(a_i)|^2$ using the original quadrature weights. The [rational check](phase_control.py) bounds

$$
0.34689711 <
\frac{\|p_0-p_1\|_1}{\|p_0\|_1+\|p_1\|_1}
< 0.34689712 .
$$

The check uses $h_i=a_i\sinh(1/40)$ to cancel a common factor. It encloses each exponential by a Taylor remainder on $[-1,1]$ followed by a sixteenth power with outward rounding. The triangle inequality excludes a prediction within 5% of both. Under the common conditional count law, the two disjoint success events have probabilities summing to at most one. Multiplying by the respective completion probabilities cannot increase the sum. **At least one pulse has success probability at most 1/2 for any decoder of these pinched records.** The worst conditional expected relative error is at least 34.689711%.

This is a counterexample to compulsory information retention by these structural tests, even on this narrow family. It places no limit on choosing a more informative instrument. The [independent obstruction](OBSTRUCTION.md) concerns arbitrary receivers in two broader source models.
