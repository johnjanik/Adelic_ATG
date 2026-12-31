# A second cut from the same probes

[Study and proofs, 18 pages](second-cut.pdf) · [Common origin](../common-origin/common-origin.pdf) · [Gravity studies](../README.md)

**The placed arithmetic apparatus determines its own second modular cut.** It needs the vacuum, the origin flow and the algebra of its operations at different times. This construction does not identify that cut with an independently measured physical distance. In one explicit current experiment we can prove exact agreement with the marked arithmetic translation. We can also reproduce all the observed correlations in another localized realization with different marked energy.

## How the same probes generate the second clock

Use the [placed three-arm exchange](../fronts/fronts.pdf#page=10) in the [selected continuous net](../../atg/emergence/atg-emergence.pdf#page=12). Keep the receiver at strength 8 and the Kraus operators of its $3/2$ and $9/4$ senders. Their [joint algebra](second-cut.pdf#page=2) is $C$. Let $M$ be the origin half-line, $\Omega$ the vacuum and $V_s=\Delta_M^{-is/(2\pi)}$. Negative $s$ contracts towards the origin. Form

$$
C_s=V_s C V_s^*,\qquad
\mathcal A=\bigvee_{s\in\mathbb R} C_s,\qquad
\mathcal P=\bigvee_{s\le 0} C_s,\qquad
N=\mathcal A\cap\mathcal P'.
$$

The placement supplies an exterior algebra with cyclic vacuum that commutes with the past $\mathcal P$. It never enters the definition of $N$. By [conditional expectation and modular analyticity](second-cut.pdf#page=3), $N\subset\mathcal A$ is a standard half-sided inclusion on the closure of $\mathcal A\Omega$. The nonzero sender contrasts make the inclusion proper. The [two clocks](second-cut.pdf#page=4) give

$$
V_s\Delta_N^{is/(2\pi)}=\exp\!\left(i(e^s-1)Q\right),\qquad Q\ge 0.
$$

At $s=\log 2$ the step moves the receiver into the commutant of the sending operations. Both contrasts then vanish. This is a separation in units set by the apparatus. The recurrent arithmetic modular state alone supplies neither this continuous flow nor the [interval placement](../detectors/detectors.pdf#page=20).

## What energy does it measure?

* [Page 5](second-cut.pdf#page=5) uses an integral of ordered resolvents to avoid subtracting infinite modular expectations. A marked exterior at $b$ commuting with the past gives $\langle Q\rangle_v\le b\langle P_+\rangle_v$ on the observed space as a form bound. The earlier placement allows $b=1$.
* [Pages 6–7](second-cut.pdf#page=6) bound message information in the same probe algebra. For the original channels the upper allowances from the two branch distributions are 0.876895301 and 0.520441939 bits per active use. They need not be optimal. A unitary has no correction. Finiteness of the energy of sharp branches is open.
* If only the original $C$ commutes with a known exterior, the energy comparison still holds for the modular form of $\mathcal A\cap C'$. It need not generate a translation. With physical vacuum wedge boosts, tangent wedges of a ball of radius $R$ and total excitation energy $E$ in its rest frame, one obtains $I(X;Y)\le 2\pi RE/(\hbar c\ln 2)$ bits for localized unitary messages. To compare $Q$ itself one must localize the **whole past**. A boost contracts one null coordinate while expanding the other. The physical wedge assignment, the value of $RE$ and thermodynamic entropy have not been derived.

## Exact recovery, ambiguity and finite precision

The [previous detector](../common-origin/common-origin.pdf#page=13) is the effect $(1+\operatorname{Im}W(f))/2$ on a single current line with $f(u)=\sqrt{105/(2\pi)}(u-1)^2(2-u)^2$ on $[1,2]$ and zero elsewhere. The opposite signals use $\eta(u)=f(u+1/4)$.

| Test | Result |
| --- | --- |
| [Probability scan](second-cut.pdf#page=8) | The contrast at alignment is 0.3035888665. Its outer scale edges are $3/8$ and $7/4$. Under the rigid displacement hypothesis these give the relative displacement $1/4$. Both edges have fourth-order onset. |
| [Binary operator history](second-cut.pdf#page=10) | A ratio $17/16$ suffices to recover the missing Weyl quadrature in the weak closure. All past scales are then used for density. A zero-free half-plane for the reversed log pulse gives the full interval $(0,2)$, hence $N=M_2$ and $Q=2P_+$. The original shifted signals leave the result unchanged. |
| [A different placement](second-cut.pdf#page=14) | The real phase $(\lambda-ik)/(\lambda+ik)$ preserves the origin, all ordered histories and the upper support limit 2. On the transformed detector wave the recovered product is 2 while the marked product diverges as $\lambda\downarrow 1/2$. The mark stays fixed during this test. |
| [Independent transport check](second-cut.pdf#page=16) | For a common scalar dilation intertwiner, if the two physical smears are unclipped rigid translates of one another, their Mellin moments fix the phase up to sign and dilation. Translation under the reconstructed clock alone cannot certify this premise. |
| [A weak late pulse](second-cut.pdf#page=17) | Replace $\eta$ by $\eta+\epsilon f(u/d)$, $d\ge 4$. The original response band is unchanged. Every nonzero $\epsilon$ moves the exact cut to $2d$, even as the extra marked energy $\epsilon^2/d$ tends to zero. A fixed binary readout has a vanishing information error. |

The polynomial receiver is a worked probe in the selected current model. Producing it from the arithmetic exchange at bounded tensor height is open. The history requires products at different times, beyond individual outcome frequencies. The [remaining test](second-cut.pdf#page=18) is to certify physical motion or bound the information lost when weak, distant parts of a preparation are omitted.

## Reproduce the work

[Checks](checks.py) · [Output](checks.txt) · [PDF generator](study.py) · [Scan](scan.csv) · [Thresholds](thresholds.csv) · [Rational angles](chain.csv) · [Phase test](filter.csv) · [Late pulses](echo.csv)

Run inside this directory. The checks read the [previous source weight enclosures](../fronts/domains.csv). Reference versions are Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8 and PyMuPDF 1.26.6. The PDF uses the Linux Liberation and DejaVu fonts. Numerical quadrature can vary slightly across platforms.

~~~sh
set -eu
d=$(mktemp -d)
cp chain.csv echo.csv filter.csv scan.csv thresholds.csv "$d"
OPENBLAS_NUM_THREADS=1 python3 -B checks.py > "$d/checks.txt"
for f in checks.txt chain.csv echo.csv filter.csv scan.csv thresholds.csv
do
    cmp "$d/$f" "$f"
done
python3 -B study.py
~~~

The numerical checks illustrate the estimates. The inclusion, density, spectral and rigidity assertions depend on the proofs. The baseline is revision `b99dee3`. See [Takesaki](https://doi.org/10.1016/0022-1236(72)90004-3), [Araki and Zsidó, Theorem 2.1](https://arxiv.org/abs/math/0412061), [Araki on relative entropy](https://doi.org/10.2977/prims/1195191148), [Bisognano and Wichmann](https://doi.org/10.1063/1.522605), [Bekenstein](https://doi.org/10.1103/PhysRevD.23.287) and [Casini](https://arxiv.org/abs/0804.2182).
