# Can arithmetic conservation select speed one?

[Manuscript source](conserved.tex) · [Verification script](check_conserved.py) · [Figure code](figures.py) · [Recorded check](checks.txt)

**An additive observable can run a successful experiment, but conservation alone leaves the field response open.** In the current model a joint orbit with a single site travels at one. Such sites carry over 95 percent of the active weight. On each new triple the logarithmic difference $D_0=\log x_1-\log x_2$ is conserved. It has a continuous distribution within the control branch of the original gate.

The proposed field generator at the value $t$ of this observable is

$$
K(t)=\frac{\sigma_t^\rho(G)-\sigma_{-t}^\rho(G)}{2i}.
$$

The rotation $\exp K(t)$ leaves the isolated sites fixed. Every faster one-particle wave changes an outgoing arithmetic probability. At long range the original position receiver has contrast greater than $1.47\times10^{-4}$ at speed one, and contrast vanishes uniformly beyond $(1+\varepsilon)T$ for each fixed $\varepsilon>0$. Changing the generator to $[G^2,[G^2,K(t)]]$ preserves the same additive charges and leaves every two-site orbit untouched, including a measurable faster component.

These statements use the current representation and common translation units of the preceding studies, at revision `34c8d43` of `johnjanik/Adelic_ATG`. A single control is shared across space within a time step. There is no derivation of independent spatial contacts, a uniform price for implementing the field rotation, a change in the outer causal limit or a physical conversion from step count to elapsed seconds.

## Reading map

| Pages | Result |
| --- | --- |
| 1–6 | The finite exchange has two active charge differences. A continuous product symmetry of the full generator fixes every joint mark. The corresponding one-arm charges commute. |
| 7–10 | Joint observables added over replicas produce a nonzero quantum fluctuation. One example travels at one. A second has half its squared norm on a faster line. |
| 11–15 | Two domain tests isolate a pair on each finite list. A change of return sign changes the outgoing probabilities and the invariant velocity subspaces. |
| 16–20 | The correlated second moment controls local receivers. Site probabilities give explicit lower bounds on the original arithmetic contrasts. |
| 21–24 | A conserved control drives the modular rotation. The continuous counterexample singles out the missing choice. |
| 25–26 | Fixed finite sets of joint shifts miss pairs. Arbitrarily slow refinement along one run suffices with the assumed field rotations. |
| 27–30 | Time scales, numerical checks, locality, resource limits and the open problem of deriving the response law. |

## Reproduce

Run in a writable copy of this directory. The script rewrites four CSV files. Python and NumPy suffice for the checks, with assertions enabled. ReportLab is needed only to regenerate the vector figures. The recorded environment used Python 3.12.14, NumPy 2.3.5 and ReportLab 4.4.9.

```sh
python3 -B check_conserved.py > rerun.txt
cmp rerun.txt checks.txt
python3 -B check_conserved.py --plot
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error conserved.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error conserved.tex
```

The [path figure](paths.pdf) and [covariance and clock figure](signals.pdf) are supplied, so the two pdfLaTeX runs can be performed independently. Use TeX Live with the packages in the preamble including Palatino math. The plot code uses Liberation Sans or the Vera fonts in ReportLab. The result is `conserved.pdf`. Floating-point last digits may vary by platform.

## What the computations establish

* [incident.csv](incident.csv) records the partial union bounds through numerator 64. The script uses integer enclosures adapted from the continuous study, an analytic tail estimate and rational bounds for the cell probabilities and the isolated pair. The rational inequalities in the checker are the certificates. Table entries are rounded for display.
* [turns.csv](turns.csv) gives $\lambda_q$, the outgoing cell difference, the single-step transfer probability and the half count of the **mean squared coefficient of the fastest shift** on 63 two-site lists. The two quadrature orders agree to relative error below $10^{-12}$. Separate rational bounds certify the $3/2$ case. A detector of nonzero width can receive other paths.
* [lists.csv](lists.csv) shows the ranks and Frobenius norms on initial integer lists of sizes two through eight at $t=0.2$. The script also checks every subset with at least two sites in $\{1,\ldots,8\}$. These finite tests verify matrix identities without assigning probabilities to those lists.
* [fluctuations.csv](fluctuations.csv) records the imaginary ordered covariance for $1<q\le2$, using the full primitive-pair count for normalization. It tends to $(\log 2-1/2)/(2\pi)$.

The code additionally checks the dimensions of additive charge spaces, 24 field and record partial traces and 2,040 complete histories in 32 two-momentum tests. The infinite-list, replica and local convergence arguments are analytic. Their interpretation depends on the assumptions made in the manuscript.
