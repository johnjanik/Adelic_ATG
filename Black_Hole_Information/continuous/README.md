# Does continuous arithmetic interaction keep matter localized?

**Result** · In the current geometry used by Adelic ATG, continuous operation alone does not force a localization width of $o(t)$. A local contact left on at every time retains a speed difference between its arms. In a second model, a homogeneous coupling can give two probes the same earliest possible signal and still spread the interaction linearly. Both conclusions concern the specified models.

**Physical status** · The earlier experiment recovered a common translation rate from two common modular cuts. The arithmetic data have yet to select physical time, an opposite translation and a common invariant cone. A speed of one in units of the selected translation is a calibration. The new calculation distinguishes the speed of the first possible signal from the speed a finite-sensitivity apparatus reports.

[LaTeX manuscript](continuous.tex) · [Checks](check_continuous.py) · [Figures](figures.py) · [Recorded run](checks.txt) · [Integer certificate](matrix48.json) · [Optional search](search.py)

## Two models, two tests of localization

Let $w_\delta(t;X)$ be the infimum of lengths of intervals containing an observable within operator norm $\delta$ of the time evolution of $X$. The limit $\delta=0$ tests exact support. The arithmetic interaction $G$ and the local current realization come from the detector and propagation studies at revision `85b5d31`.

1. **Fixed contact.** For $H=\sum_j v_j\Pi_j+\kappa G$ with positive arm rates, the width of $G$ is at least $(\max_j v_j-\min_j v_j)t-2L$ after one passage, at sufficiently small fixed error for any finite coupling. A time-ordered expansion gives the matching slope for $r=2|\kappa|(0.0224)L/\min_jv_j<1$ at positive error. With $L=1$, $\kappa=8$, rates $(1,1/2,3/4)$ and $\delta=0.0028$, the bounds are $\max(0,t/2-2)$ and $t/2+7$ for $t\ge2$. With all rates one, the upper bound is three. Adding the local term changes stationarity of the original vacuum. The weak-coupling construction transports both the state and the cuts.
2. **Uniform transport.** All currents start with unit speed. Use $C=I+\pi_\rho(G)$ as the speed operator in $H_C=\mathrm d\Gamma(pC)$. This choice of a coefficient on the current multiplicities preserves the vacuum. It has a modular realization by comparing different cuts. The local representative of $G$ has width slope $\operatorname{diam}\sigma(G)$ between 0.03797 and 0.03819 for $0\le\delta<0.002805$. Both independent current tests have a front at $1+\max\sigma(G)$ between 1.02230 and 1.02238. The center of energy for common translation moves at one.

The second model uses the same arithmetic operator on another representation space. It does not construct an interacting field by integrating the original local contact over all positions. Neither choice of Hamiltonian is claimed to be intrinsic to ATG.

## Position conditioning and the front

The reference spectral law is atomic with dense support. More than 95% of its probability is at speed one. The earliest possible signal can have extremely small weight.

For integer $m\ge 2$, keep records with $x_1,x_2>1/m$ and $x_3>1/m^2$. In the uniform model, prepare the current in the real direction defined by this projection acting on the state vector, normalized to a unit vector. Leave the receiving current fixed. This assumes access to those source directions. Whether the original local arithmetic operations alone can prepare them remains open.

The earliest front has speed $c_m$ given by one plus the norm of the rational convolution restricted to $1/m<q<m$. The unconditioned front speed $c_+$ satisfies

$$
\lim_{m\to\infty}(\log m)^2(c_+-c_m)=
\frac{\pi^2}{4}\sum_{q>1}\lambda_q\log^2 q \in (0.003529,0.003702).
$$

At $m=32$ the gap is greater than 0.00024, although the normalized response differs by less than $1.1\times10^{-14}$ at every distance and time. A slower preparation alone does not tell us the largest response speed accessible to an entire sector.

## Reading guide

| Pages | Argument |
| --- | --- |
| 1–3 | State the clock and width tests, the arithmetic trace weights, the product state and three local projections. |
| 4–8 | Leave the original contact on. Prove separation at every finite strength and bound the propagation of nested commutators. Check the state and the probability test separately. |
| 9–11 | Construct the uniform comparison with positive energy and prove the exact asymptotic width by Weyl probes. |
| 12–16 | Find the full spectral interval, prove almost every joint orbit is finite, and certify the endpoints and second moment. |
| 17–18 | Bound the atom at one and exhibit positive weights at $1\pm\lambda_{3/2}$. |
| 19–21 | Compute the front, the finite-threshold speed and the energy distribution of a finite-energy current pulse. |
| 22–25 | Keep the receiver fixed. Compute the conditional speed, prove the sharp logarithmic law and bound the probability near the full edge. |
| 26–28 | Separate finite approximations of modular cuts from the unresolved implementation cost and physical interpretation. |

## Reproduction

Use Python with assertions enabled. The recorded run used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.9. In this directory the first command regenerates eleven tables. The second also regenerates the four vector figures using Liberation Sans or ReportLab's Vera fallback. The supplied figures suffice for building the manuscript with pdfLaTeX and TeX Live including Mathpazo, Helvetica, microtype, fancyhdr and hyperref.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_continuous.py
OPENBLAS_NUM_THREADS=1 python3 -B check_continuous.py --plot > rerun.txt
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error continuous.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error continuous.tex
```

The checker encloses the shell integrals through shell 48 in units of $10^{-20}$ with separate bounds for the omitted volume and arithmetic mass. It uses integer bounds for $2\lambda_q$ in units of $10^{-14}$ and includes all 19,947 reduced ratios $q=a/b>1$ through numerator 256. The omitted tail of the symbol is at most $V^{-3}/256^2<0.00006980$. A multiplicative sign test and a positive matrix give two bounds on the width slope. The signed redistributions in the matrix preserve every sum at a fixed ratio. The checker verifies those sums and all 48 positive leading minors with exact integer operations.

To look for another certificate, run `OPENBLAS_NUM_THREADS=1 python3 -B search.py 48` in a separate copy, then rerun the checker there. The search overwrites `matrix48.json` and depends on floating-point optimization. Verifying the supplied certificate does not require repeating the search.

## Tables

| Table | Calculation |
| --- | --- |
| [heights.csv](heights.csv) | Partial sums, multiplicative sign test, tail and norm bounds at selected heights. |
| [edges.csv](edges.csv) | Lower and upper ticks and sign for each reduced ratio through numerator 48. |
| [minors.csv](minors.csv) | Exact leading determinants of the redistributed integer matrix. |
| [spectrum.csv](spectrum.csv) | Rational lower and upper bounds for the maximum, minimum and diameter. |
| [moments.csv](moments.csv) | Union bound for incident edges and second-moment enclosures through height 64. The separate large-height estimate for the union is on p. 17. |
| [contact.csv](contact.csv) | Unit interval, error 0.0028. Order minus one means that the upper theorem requires a smaller coupling. The last column is the bound on the error of the free approximation at order zero. |
| [width.csv](width.csv) | Width bounds for coupling eight, the slope term and the equal-rate comparison. |
| [boxes.csv](boxes.csv) | Finite boxes of powers of 2 and 3, with the three ratios $2,3,3/2$. Eigenvalue and overlap checks for side lengths 2 through 20. |
| [pulse.csv](pulse.csv) | Contributions from selected isolated orbits only, at times 0, 100 and 600. |
| [energy.csv](energy.csv) | Standard deviation of energy location and the linear contribution to total spread. |
| [filters.csv](filters.csv) | Path lengths for $3/2$, lower and upper speed gaps, bounds scaled by $\log^2m$ and bounds on excluded probability. |

The printed decimal diagnostics and plotting tables are rounded. The inequalities in the manuscript use rational bounds checked before conversion. The finite matrices, waveforms and quadrature are independent numerical diagnostics. The arguments about modular comparison, localization and the asymptotic laws are analytic.
