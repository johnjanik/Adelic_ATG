# Limits of a fixed budget for unknown coherent pulses

[Budget protocol](PROTOCOL.md) · [Count experiment](experiment.py) · [Original score](../receiver.py)

The holdout tests a restricted family of two log Gaussians. Here we enlarge the class to real smooth pulses $f$ compactly supported in $v>0$. Even with **both the integrated energy and the sampled energy fixed to one**, no finite list of arithmetic frequencies gives uniform recovery. A second argument applies to every measurement on a fixed finite number of copies of the continuum coherent state.

## The target and the claim

Write $\delta=0.025$, $a_i=e^{i\delta}$ for integer indices $-200\le i\le200$, and $s=\sinh\delta$. The 399 interior weights are $h_i=(a_{i+1}-a_{i-1})/2=a_i s$. Define

$$
E_f(v)=\pi|f'(v)|^2,\qquad
F_f(k)=\int_{\mathbb R} f(e^t)e^{ikt}\,dt,\qquad
p_i(f)=h_i E_f(a_i).
$$

When $\sum_i p_i(f)=1$, the benchmark score is $\|\widehat p-p(f)\|_1$ with $\widehat p_i=h_i\widehat E_i$. We construct 399 pulses with $p(f_j)$ equal to the distinct unit vectors $e_j$. For either access model below, every decoder has worst-case expected score at least **1**, and worst-case probability of scoring below 5% at most **1/399**. Worst case means the supremum of the error or infimum of the probability over the enlarged class. Count exhaustion as failure and assign it the zero prediction for the error calculation.

## Pulses invisible to any finite frequency list

Take any finite set $K$ of real frequencies, including all the labels used for source data. Let $r=\delta/8$ and choose a smooth real function $\chi$ supported in $(-r,r)$, equal to one near zero, with $0\le\chi\le1$. For integers $n>\max_{k\in K}|k|$ put

$$
H_n(t)=
\frac{\prod_{k\in K}(\partial_t^2+k^2)\,[\chi(t)\sin(nt)]}
     {n\prod_{k\in K}(k^2-n^2)}.
$$

Its Fourier transform vanishes at every $\pm k$ in the list. Near zero $H_n(t)=\sin(nt)/n$, so $H_n'(0)=1$. For fixed $K$, the product rule gives $H_n=O(n^{-1})$ and $H_n'=\chi\cos(nt)+O(n^{-1})$ uniformly. Therefore

$$
J_n=\int e^{-t}|H_n'(t)|^2\,dt
\longrightarrow \frac12\int e^{-t}\chi(t)^2\,dt
\ \in (0,s).
$$

The limit follows from oscillatory averaging and is at most $\sinh r$. For large $n$ define

$$
G_n(t)=H_n(t)+\sqrt{e^{3r}(s/J_n-1)}\,H_n(t-3r).
$$

The two supports are disjoint. The translated term contributes exactly $s-J_n$ to the weighted derivative integral, so $\int e^{-t}|G_n'|^2dt=s$. The derivative at zero remains one and the same spectral zeros persist.

For each interior node set

$$
f_j(v)=\sqrt{\frac{a_j}{\pi s}}\,G_n(\log(v/a_j)).
$$

Changing variables gives $\int E_{f_j}(v)\,dv=s^{-1}\int e^{-t}|G_n'|^2dt=1$. The log support relative to $a_j$ lies in $(-r,4r)$, so only node $j$ contributes. There $E_{f_j}(a_j)=1/(a_js)$, giving $p(f_j)=e_j$. The pulses have mutually disjoint supports, fixed support windows and uniformly bounded peak density as $n$ increases.

Every $F_{f_j}$ vanishes on $K$ by translation and scaling. Thus the [source program](experiment.py) gives identical count and exhaustion laws for all 399 pulses, even before rounding the source rotations. This applies to any protocol whose only source dependence is through the listed samples, including adaptive choices within a fixed finite menu. More shots cannot distinguish identical laws.

For any prediction $x$, the triangle inequality gives $\|x-e_j\|_1+\|x-e_l\|_1\ge2$ for $j\ne l$. Taking expectations under the common law proves the error bound. The success balls around all 399 vectors are disjoint, so their probabilities sum to at most one.

## Any joint measurement on a fixed number of copies

Now allow the receiver unrestricted measurements on $M$ copies of the coherent state, with no other source information. In the [current convention](../../../atg/emergence/atg-emergence.tex), $\xi_f(p)=ip\widehat f(p)$ for positive momentum, with measure $dp/p$ and vacuum overlap $e^{-\|\xi_f\|^2/2}$. By Cauchy–Schwarz and Parseval,

$$
\|\xi_{f_j}\|^2=\int_0^\infty p|\widehat f_j(p)|^2\,dp
\le 2\pi\|f_j\|_2\|f_j'\|_2=O(n^{-1}).
$$

Indeed $\|f_j'\|_2=1/\sqrt\pi$ and $\|f_j\|_2=O(n^{-1})$ uniformly over the finite grid. The trace distance to $M$ vacuum copies is $\sqrt{1-e^{-M\|\xi_{f_j}\|^2}}$. Its maximum $\epsilon_n$ tends to zero for fixed $M$.

Every output law is then within total variation $\epsilon_n$ of the same vacuum output law. Disjoint success balls give a minimum success probability at most $1/399+\epsilon_n$. Any two output laws have a common part of mass at least $1-2\epsilon_n$. Integrating the triangle inequality on that part shows that the larger expected error is at least $1-2\epsilon_n$. Let $n$ grow to obtain both claims.

These examples use arbitrarily high oscillation frequencies. A shape restriction, a bound on higher derivatives or a different source oracle can change the problem. The result does not assert that preparing the counterexamples has bounded arithmetic cost. It limits guarantees for receivers given arbitrary incident coherent pulses under the two stated access models.
