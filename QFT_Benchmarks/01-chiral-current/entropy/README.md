# 01.C · Entropy and the energy of a chiral current

[12-page study](entropy.pdf) · [Proof source](entropy.tex) · [Numerical log](checks.txt) · [Original experiment](../README.md) · [QFT benchmarks](../../README.md)

**The missing term in our fair-sign test is a von Neumann entropy change.** For this family, the ordinary entropy difference on any increasing exhaustion by finite symplectic modes converges to the Holevo quantity in the [previous response calculation](../../../Black_Hole_Information/modular-response/modular-response.pdf#page=4). The sum with relative entropy recovers the weighted mean null flux. There is no absolute local density-matrix entropy on the type III half-line algebra.

## Three calculations to keep separate

1. **Original arithmetic space.** Use the trace $\tau$ of the [finite corner](../../../atg/measured/atg-measured.pdf#page=3) and density $r$ to define $S_\tau=-\tau(r\log r)$. The reference Hamiltonian is minus the ATG depth up to a constant. Conditional expectations that preserve both the trace and the reference keep its mean fixed. The relative entropy they remove becomes an equal increase of trace entropy. The [first-shell tilt](arithmetic.csv) has entropy and modular energy slopes 0.1364679251 and relative entropy slope zero. See [pp. 2–3](entropy.pdf#page=2).
2. **Selected chiral field.** At a fixed cut, $D+\Delta S$ equals the change in one-sided vacuum modular energy. For coherent mixtures this is the right boost moment of the stress. The finite-mode limit is proved for the stated families. The emergence of this field representation from [arithmetic fluctuations](../../../atg/emergence/README.md) uses a particular limiting experiment. Its vacuum modular Hamiltonian differs from the depth observable.
3. **Hypothetical gravitational sector.** Under a stationary generalized second law for both signs of the constructed pure perturbations, the first-order change of geometric entropy between two cuts must equal the difference of the two modular energy changes. The theorem uses no prescribed area formula. Neither the generalized second law nor a physical horizon follows from this computation. See [pp. 7–10](entropy.pdf#page=7).

## A measured difference between entropy and energy

At $a=1$, flipping a fair sign preserves the [one-mode](mode.csv) excess modular energy 5.928375 nats at unit amplitude. It moves 0.691990 nats from relative entropy to entropy change. At amplitude 0.01 it moves over 99.9% of the energy measured in modular units.

For another test, a single Gaussian random amplitude of variance $t$ multiplies the archived pulse. All first moments vanish after averaging. We compute $D$ by an integral and $\Delta S$ by directly comparing two symplectic spectra. The grading compares curvature divided by $2\pi$ to the ensemble mean energy density. The separation of the terms depends on the state, including its higher moments for non-Gaussian ensembles.

| Amplitude variance | Error from $D$ alone | Error from $D+\Delta S$ |
| ---: | ---: | ---: |
| 1 | 3.011% | 0.383% |
| 0.1 | 19.038% | 0.383% |
| 0.01 | 52.096% | 0.383% |
| 0.001 | 76.346% | 0.383% |
| 0.0001 | 90.751% | 0.383% |

[Cut values](cuts.csv) · [Profile errors](profiles.csv) · [Calculation](current_check.py)

These are synthetic ordered covariances on 64 probes and 401 cuts. The invariant combined error is predicted by the quadratic Gaussian reference Hamiltonian. This is a consistency check on the original pulse. The [finite-count allowance](../budget/README.md) has yet to cover learning the second moments or the vacuum.

## A signed test without choosing an area coefficient

For disjoint real current smears $g,h$, the unitary $\exp(i\epsilon\Phi(g)\Phi(h))$ prepares a pure state with relative entropy bounded by $C\epsilon^2$ at all cuts to the right of $g$. Its entropy change has a generally nonzero linear term. By selecting $h$, one can realize any prescribed smooth compact first-order stress profile on the future side of a fixed cut. The integrated stress is compensated on the earlier side at first order. This uses a joint operation on separated observables. Its physical preparation and arithmetic implementation cost remain open.

For cuts $a<b$, the [conditional theorem](entropy.pdf#page=9) fixes the geometric entropy derivative to

$$
2\pi\int_a^\infty [(v-a)_+-(v-b)_+]\,\delta T(v)\,dv .
$$

The [two-bump example](shear_check.py) has a slope of 0.07369021919 nats per unit perturbation, with zero stress between the cuts. Comparing this theorem with an independently measured area response $\eta$ times the same integral would give $s_A\eta=2\pi$. Only if $\eta=8\pi G_{\rm far}$ is justified separately would this give the slope $s_A=1/(4G_{\rm far})$. The area normalization and an absolute entropy law remain open.

## What can replicas measure?

The [cycle test](replica.csv) estimates entropy from moments of a finite doubling block using up to 13 copies per cyclic observable. The [truncation proof](entropy.pdf#page=11) needs a density bound for uniform accuracy. An explicit diffuse-shell example gives order-one entropy loss invisible in the limit to any fixed number of copies. This obstruction allows arbitrary preparation complexity.

## From one cut to two

The [next study](../second-law/README.md) derives a nonnegative balance for nested observations from the entropies of replica mixtures. The signed states here leave the entire intervening matter algebra unchanged while changing the exterior entropy.

## Reproduce

In a copy of this directory, with its parent study available, use Python 3.12, NumPy, SciPy and ReportLab. The TeX build uses pdfLaTeX with the usual mathematics, fonts, graphics and recommended packages. Run from this directory.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for file in arithmetic_check mode_check current_check shear_check replica_check
do
    python3 -B "$file.py"
done > checks.txt
python3 -B stress_plot.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode entropy.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode entropy.tex
~~~

The scripts read only the parent study's archived records, sign-control table and numerical modules. No external download is needed. Last digits may vary by linear algebra library. The [literature notes](entropy.pdf#page=12) distinguish instantaneous squeezing from smooth spacetime smearing and specify the gravitational assumptions.
