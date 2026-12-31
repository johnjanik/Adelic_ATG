# Can two null clocks measure a body?

[Fourteen-page study](paired-cuts.pdf) · [Earlier null bound](../null-bound/null-bound.pdf) · [Research index](../README.md)

**The two clocks can fix an energy times a longitudinal length.** The current arithmetic hypotheses leave the three-dimensional size of a body undetermined. Even ordinary free fields give examples in which the same marked state, translations, energy and longitudinal wedge clocks correspond to different enclosing radii.

## What follows from the modular data

Work in the [continuous marked fluctuation representation](../../atg/emergence/atg-emergence.pdf#page=10). This is a choice of limit. The recurrent arithmetic state on the finite corner alone does not give a proper standard half-sided inclusion.

1. [Reverse the marked shift](paired-cuts.pdf#page=2) on one particle. Its imaginary powers give the reciprocal $Q=1/p$. The Fock translation adds these reciprocals. The commutant alone supplies no second generator. Opposite half-sidedness permits $Q=\kappa(z)/p$ for a positive cylinder function $\kappa$. It does not even guarantee commutation without compatibility of the two inclusions.
2. [Use a single receiver](paired-cuts.pdf#page=4). For strongly commuting positive translations, put $u=t+x,\ v=t-x$ and write $M(u,v)$ for the translated right wedge, $K(u,v)=-\log\Delta_{M(u,v),\Omega}$. Choose $a<b,\ c<d$. Set $R_+=(b-a)/2,\ R_-=(d-c)/2$. In natural units the clock difference gives

$$
B_D=\frac{K(a,d)-K(b,c)}{4\pi}
   =R_+P_++R_-P_-=R_{\parallel} H_D,
\qquad R_{\parallel}=\sqrt{R_+R_-}.
$$

Here $H_D$ is the energy in the frame of equal null widths. [Modular flow separates](paired-cuts.pdf#page=6) the two terms by their opposite weights. For regular signal vectors agreeing with the vacuum on both exteriors, every measurement in $M(a,d)\cap M(b,c)'$ obeys

$$
 I(X;Y)\ln 2\ \leq\ \chi_D\ \leq\
 2\pi\langle B_D\rangle_{\bar\rho}-D(\bar\rho_D\Vert\omega_D).
$$

The brackets use the mean of the global preparations. The relative entropy uses their restrictions to the region. [Page 5](paired-cuts.pdf#page=5) gives the domain assumptions and the correction for leakage. Two separate nested steps from zero already give a sum of expectations, even without an order-independent action of spacetime translations.

## Two different failures of uniqueness

**Energy from the original line.** For an exact higher-dimensional Poincaré extension, a [null rotation test](paired-cuts.pdf#page=8) forces the spectral measures of $4P_+P_-$ on $P_+>0$ to be absolutely continuous. Plain reversal gives a one-particle atom at 4. The continuous mark space admits other realizations. [Two free scalar completions](paired-cuts.pdf#page=10) assign the same original unit-null-energy pulse total energy 2 or 3. The second translation changes in this comparison.

**Radius even with both translations fixed.** For a [different fixed preparation](paired-cuts.pdf#page=11), vary the transverse placement of one of two independent equal-mass fields relative to the other. All longitudinal wedge algebras, translations and full modular generators coincide on the marked Hilbert space. The energy remains 4. Local probes determine the exact least enclosing radius in the common rest slice.

| Transverse offset | Longitudinal half-width | Spatial radius | Slab ceiling in bits | Ball ceiling in bits |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1 | 36.259 | 36.259 |
| 2 | 1 | 2 | 36.259 | 72.518 |
| 8 | 1 | 5 | 36.259 | 181.294 |

These are upper bounds for localized ensembles with the specified mean energy. They are independent of any claim about the entropy of a single excitation. See the [full table](registration.csv). A [transverse wedge clock](paired-cuts.pdf#page=13) tied to a common origin detects the displacement. The scalar examples test identifiability of physical spacetime from the existing data. They do not supply a microscopic ATG preparation or identify the transverse arithmetic metric with a Euclidean metric.

## What would suffice physically

An encoding with $\langle B_D\rangle\le R\overline E_{\rm phys}/(\hbar c)$ would suffice for the physical information inequality. A physical vacuum wedge interpretation and a common enclosing ball give this comparison. To infer the thermodynamic Bekenstein bound one also needs a justified entropy comparison, for instance a sequence of reliably readable microcanonical codes. [Page 14](paired-cuts.pdf#page=14) quantifies the finite decoding error. The [black-hole area law](../area-law-audit/area-law-audit.pdf) remains a separate question.

A next test is whether a single arithmetic interaction can define transverse wedge measurements with the same origin for distinct residue channels. Its action on a small region would then test the relative placement directly.

## Reproduce

Run the [numerical checks](checks.py) and [PDF generator](study.py) from this directory. Reference versions are Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, ReportLab 4.4.9 and PyMuPDF 1.26.6 with Liberation and DejaVu fonts in the Linux system font directory.

~~~sh
set -eu
d=$(mktemp -d)
cp registration.csv "$d/reference.csv"
OPENBLAS_NUM_THREADS=1 python3 -B checks.py > "$d/results.txt"
cmp checks.txt "$d/results.txt"
cmp registration.csv "$d/reference.csv"
python3 -B study.py
~~~

The [log](checks.txt) covers the reflection, the phase obstruction, the two modular weights, the polynomial pulse, transverse mass shells, spectral bands and impulse localization. The numerical checks illustrate the arithmetic and normalizations. They do not establish operator inclusions or Lorentz covariance. The proofs and their assumptions are in the study.

The study builds on the [classification of opposite translations](../modular-response/modular-response.pdf#page=9), [relative modular identity](../trace-test/trace-test.pdf#page=11) and [transverse Lorentz test](../ward/ward.pdf#page=13). External references include [Bisognano and Wichmann](https://doi.org/10.1063/1.522605), [Longo and Witten](https://arxiv.org/abs/1004.0616), [Morinelli, Tanimoto and Wegener](https://arxiv.org/abs/2107.00039), [Bekenstein](https://doi.org/10.1103/PhysRevD.23.287), [Casini](https://arxiv.org/abs/0804.2182) and [Longo and Xu](https://arxiv.org/abs/1802.07184).
