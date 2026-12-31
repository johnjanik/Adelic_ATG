# Can one exchange set a common origin?

[Study and proofs, 19 pages](common-origin.pdf) · [Paired modular clocks](../paired-cuts/paired-cuts.pdf) · [Gravity studies](../README.md)

**The existing three-arm exchange is insufficient.** An interaction acting at one spatial point can align the sites that it connects. The full rational sum has distinct active groups whose relative transverse displacement it cannot detect. This remains true without removing any small terms. There is a conditional route to the physical Bekenstein information bound that needs less than a reconstruction of the smallest enclosing sphere.

## What one exchange can move

Take the [trace-weighted interaction](../continuous/continuous.pdf#page=3)

$$
G=\sum_{q>1} h_q^2 h_{q^2}(J_q+J_q^*),\qquad
J_q=w_q\otimes w_q\otimes w_{1/q^2}.
$$

Write $\chi(y)$ for the sign of the first nonzero digit of the 3-adic component, with 1 positive and 2 negative. Two independent fair signs commute with every joint step,

$$
S_{12}=\chi(y_1)\chi(y_2),\qquad S_3=\chi(y_3).
$$

The first two arms acquire the same sign. The third multiplier is a square, so the third sign even survives [separate access to the third-arm factors](common-origin.pdf#page=3). Each sign of $S_3$ carries about 0.00070261 of the original state probability on the selected active $3/2$ source.

* [Pages 4–5](common-origin.pdf#page=4) show why the joint steps, diagonal records and arithmetic modular phases cannot generate a transverse Lorentz shear within their finite orbit matrices. This test concerns one-particle transformations. Independent arm slices can change the orbit.
* [Page 6](common-origin.pdf#page=6) considers the different action of independently marked prime steps on primitive numerator and denominator labels. If all these steps must preserve a position offset, [ergodicity](../dirac-mixing/dirac-mixing.pdf#page=7) makes it constant. Physical preservation of that offset is an additional requirement.
* [Pages 7–9](common-origin.pdf#page=7) grant a scalar spacetime in which every joint step acts pointwise. For a proposed diagonal shift $D$ the transverse clock tests the sum $\sum_{i<j}|G_{ij}|^2(d_i-d_j)^2$. It vanishes for independent translations of connected components. Two active unit impulses can have fixed energy 4 and longitudinal half-width 1 while the spatial radius is $1+\ell/2$.

## A joint information inequality

Use a fixed ensemble and one receiver. For finitely many independent vacuum factors, let each have its own pair of cuts. The signals and detector may use correlations across the factors. With the domain and joint exterior conditions on [page 10](common-origin.pdf#page=10), define

$$
\mathcal C=\inf_{\rm profiles}
\left[\sum_j(R_{+,j}\overline E_{+,j}+R_{-,j}\overline E_{-,j})
+\frac{\overline{D_{L'}+D_N}}{4\pi}\right].
$$

Here the relative entropies on both joint exteriors measure leakage. The bound is $I(X;Y)\ln 2\le 2\pi\mathcal C$. If a physical ball has enclosing wedges among these profiles and their translations account for the full energy in its rest frame, then $\mathcal C\le R\overline E_{\rm phys}/(\hbar c)$ with exact exterior agreement. The unknown shifts and changes of frame need not be measured separately. In the [opposite-boost example](common-origin.pdf#page=12) with boost factor four, a single rectangle costs 34. The adapted profile recovers 4.

## Why the physical comparison is a separate step

[Pages 13–15](common-origin.pdf#page=13) test alternative identifications with an ordinary scalar theory. The phase $\exp(i\sin(k\log d))$ in modular frequency preserves the origin wedge, vacuum, common dilation and site matrices. It changes the physical assignment of the translations. The arithmetic operators themselves stay fixed. One physical detector in a ball of radius 3 has a probability difference above 0.295 on two signals of energy 2 each. Its pullback lies at operator norm distance 1/2 from every tested finite region.

[Pages 16–18](common-origin.pdf#page=16) allow a different binary receiver. For each integer $d\ge3$ minimize the mean product with exterior correction over effects giving contrast at least 0.2. The class includes arbitrary finite groupings of the equal-mass scalar species after momentum-independent real orthogonal changes of basis, with separate endpoints. For positive constants $a$ and $N$ independent of $d$ the resulting cost satisfies

$$
a d^{-N} A_d\le C_d\le 6 A_d+1,\qquad
A_d=I_0(\sqrt d-1/\sqrt d),\qquad
\lim_{d\to\infty}\frac{\log C_d}{\sqrt d}=1.
$$

The lower bound uses uniform exterior approximation of a coherent signal in a thin slab. The upper bound uses only the central scale of a current pulse. The same limit holds for the mean product without correction. This is an energy-length comparison in modular units, distinct from the tensor height of a circuit. The scale $d$ labels possible assignments of spacetime to the current data. Neither the free fields nor the realization of all these probes at finite arithmetic cost has been derived.

The examples show a failure of physical identification. They do not violate the Bekenstein bound. Relating readable information to thermodynamic entropy also requires a separate argument. A [second calibrated longitudinal wedge](common-origin.pdf#page=13) would exclude this particular phase freedom. Deriving its placement by an arithmetic preparation remains open.

## Reproduce the work

[Checks](checks.py) · [Recorded output](checks.txt) · [PDF generator](study.py) · [Frame comparison](frames.csv) · [Pulse energies](phase.csv) · [Readout estimates](readout.csv)

Reference versions are Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8 and PyMuPDF 1.26.6. The generator uses Linux Liberation and DejaVu system fonts. Run in this directory.

~~~sh
set -eu
d=$(mktemp -d)
cp frames.csv phase.csv readout.csv "$d"
OPENBLAS_NUM_THREADS=1 python3 -B checks.py > "$d/checks.txt"
for f in checks.txt frames.csv phase.csv readout.csv
do
    cmp "$d/$f" "$f"
done
python3 -B study.py
~~~

The checks cover all 19,947 reduced ratios through numerator 256, 300 graph forms, 500 changes of frame, the mass normalization, scale phases, the exact symplectic pairing and five cutoff integrals. The readout table contains a constructive upper bound and the single null energy. It leaves the exact optimum open. The infinite-dimensional statements depend on the proofs. The baseline is revision `0976591`. See also the [detector construction](../detectors/detectors.pdf#page=20), [null rotation test](../ward/ward.pdf#page=13), [scalar wedge theorem](https://doi.org/10.1063/1.522605), [Bekenstein](https://doi.org/10.1103/PhysRevD.23.287) and [Casini](https://arxiv.org/abs/0804.2182).
