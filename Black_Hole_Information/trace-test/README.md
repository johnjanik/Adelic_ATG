# Can arithmetic probabilities detect a long-wavelength metric trace?

The question comes from the Ward study at revision `ba6b511`, pages 20–22. A local theory with volume-preserving coordinate symmetry can have a propagating scalar $\phi=\eta^{\mu\nu}h_{\mu\nu}/4$. Would its change of the original adèle position probabilities cost enough physical energy to exclude a long-range scalar force?

**Result** · Neither required uniform estimate follows from the constructions tested here. A metric-to-state map has yet to be derived. The microscopic statement is about arithmetic states. The energy counterexample uses the selected null limit and a stated choice of propagation. The marked-prime calculations use the static action of the earlier force studies.

[LaTeX manuscript](trace-test.tex) · [Checks](check_trace.py) · [Figures](figures.py) · [Recorded output](checks.txt)

## Read the argument

- **Pages 2–6** · Original positions are stationary for modular time. Even the complete joint position law loses the coherent signal on the replica schedule. Its relative entropy tends to zero, although a noncommuting measurement retains positive information. A separate change of probability can leave the expectation of the modular Hamiltonian fixed.
- **Pages 7–12** · The rational sum and the half-line calculation agree for a family of coherent packets. In the propagation model with $\Lambda=1$, a fixed-norm packet has modular cost $3\pi$ at the first cut and physical energy $(1+7/(128\pi^2))/R$. At fixed field norm the respective orders are $1/R$ and $1/R^2$.
- **Pages 13–19** · Forgetting height gives observation norm $\delta$ on $u^2+B\le\delta^2$ and an exact kernel. The susceptibility for a fixed contrast of numerator classes 1 and 2 modulo three diverges even in shrinking bands. Its correction to the potential relative to $1/R$ decays as a constant times $1/(\log\log(\Lambda R))^2$. This concerns primitive arrow residues, a different record from an original position.
- **Pages 20–21** · The heat measurement of the Hessian reads the limiting density at the lowest heights under the hypotheses of (15). Its finite-time response is nonuniform as the wavelength increases.
- **Pages 22–24** · The vacuum half-line algebra has trivial centralizer in the chosen representation. A detector with small modular motion obeys a quantitative bound on its sensitivity. The estimate applies already on the arithmetic replicas.

## A weaker test for a massless scalar

For cuts $a<b$ and the states specified on page 11,

$$
E_{\rm phys}\ge\frac{D_a-D_b}{2\pi(b-a)} .
$$

Here $D_c$ is the relative entropy on the algebra of the half-line beyond cut $c$. To apply this inequality to the original cells one must show how to measure them in that algebra. If $D_b$ is at most a fixed fraction $\kappa<1$ of $D_a$ to quadratic order and the measurement in the earlier algebra has Fisher information $\mathcal I_R$, the physical energy coefficient is at least $(1-\kappa)\mathcal I_R/[4\pi(b-a)]$. For unit null field profiles and a cut separation proportional to $R$, even sensitivity falling more slowly than $1/R$ would exclude ordinary massless scalar dispersion on those profiles. This test does not derive the Einstein equations or fix $\lambda/(8\pi g^2)$.

## Reproduce

Use Python 3 with NumPy 2 or later and SciPy. Plotting also requires ReportLab. The recorded run used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9. In this directory the first command rewrites the nine data tables. Add `--plot` to regenerate the four included vector figures. The plotting code prefers Liberation Sans and falls back to Bitstream Vera from ReportLab.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_trace.py
OPENBLAS_NUM_THREADS=1 python3 -B check_trace.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error trace-test.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error trace-test.tex
```

The PDF build uses TeX Live with Palatino, Helvetica, microtype, booktabs, fancyhdr and hyperref. The included figure PDFs are sufficient to build the paper. Small differences in the final floating-point digits are possible across numerical libraries.

| Data | Reproduction scope |
| --- | --- |
| [rotation.csv](rotation.csv) | 40 two-level rotations with $q=3/2,2,3,7$. The entropy uses natural logarithms. |
| [blocks.csv](blocks.csv) | 24 seeded six-level generators at four replica counts. Includes the diagonal likelihood estimate, symmetric logarithmic derivative, and both modular motion bounds on page 22 for the normalized optimal detector. |
| [packets.csv](packets.csv) | 15 dilations with independent position, Mellin and momentum integrals. The two cuts include the test of the complement term in (7). |
| [lattice.csv](lattice.csv) | 27 sums over coprime pairs up to height 4096. The log-coordinate test differs from the packet used to evaluate $3\pi$. These sums evaluate the quadratic coefficient, without simulating the replica schedule. |
| [soft.csv](soft.csv) | 12 equal-norm height profiles with equal radial costs and different averages. The last column illustrates adding a constant $0.75$ to the squared mass. |
| [static.csv](static.csv) | 50 height-weight integrals for (10), checked with two quadratures. |
| [survival.csv](survival.csv) | Sampled products of one and two unit characters using all 148,933 primes through two million. |
| [response.csv](response.csv) | 65 estimates of (14) for $\alpha=1/2$ using $8\le-\log t\le100000$. The inverse bounds give the minimum cost for unit response. |
| [heat.csv](heat.csv) | 225 evaluations of (16) against Fréchet derivatives of matrix exponentials. |

The susceptibility calculation resolves first excited primes below 150,000 and accumulates the rates in logarithmic coordinates through 300,000. It compares the retained rates against a cutoff of 200,000. To control the tail, $L_j=\operatorname{lcm}(1,\ldots,j)\ge2^j/(j+1)$ follows by bounding the largest binomial coefficient in row $j$ by $L_j$ prime by prime. Summing over primes up to $j$ costs at most a constant times $j^2$. The script uses a conservative multiple of $(j+1)^2 2^{-j}$ for the omitted tail and bounds later first excitations together. The estimates use floating-point arithmetic. The asymptotic conclusions depend on the proofs, independently of numerical extrapolation.

The paper links to the arithmetic baseline. For a checkout of the study, the earlier gravity manuscripts are in sibling directories and the numbered Foundations manuscripts are under `atg/` at the repository root.
