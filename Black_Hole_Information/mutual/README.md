# Can two probes certify a displacement?

[Study and proofs, 18 pages](mutual.pdf) · [Previous question](../second-cut/second-cut.pdf#page=18) · [Gravity studies](../README.md)

**Two independent systems can test a common arithmetic coordinate. Physical rigidity is still underdetermined.** The comparison uses rational arrows and coherent operations on the same input cells. It never moves one probe by the translation recovered from the other. A common change in the assignment of the two probes to physical waves preserves the observations while turning two rigid copies into different shapes.

## An experiment with two matter systems

Use the marked compressed arrows $w_q$ and trace weights $\lambda_q=h_q^2h_{q^2}$ of the [earlier interaction](../fronts/fronts.pdf#page=2). The [two-body design](mutual.pdf#page=3) takes

$$
F=\sum_{q>1}\lambda_q(w_q\otimes w_q^*+w_q^*\otimes w_q).
$$

One system starts at the trace and the other at the arithmetic state. A local filter on one arithmetic input gives the trace with probability $V/Z\simeq0.621954$. The product of two unmodified arithmetic states is stationary under this coupling. The choice of this interaction and the asymmetric preparation are part of the experiment.

For total $T$ and first step $d$, use $P=P_TP_d$ and $v=w_TP=w_{T/d}w_d$. The derivative of the complex correlation of $v\otimes v^*$ at zero strength is $-i\lambda_T(1-T^{-1})\tau(P)\psi(P)$ for $T>1$. At strength 8 the [full infinite sum](mutual.pdf#page=4) gives an imaginary magnitude above **0.000503** at $T=3/2$ via $d=2$. A local binary product has half this mean in magnitude.

Suppose the first system actually applies scalar step phases $a(q)$. Compare its direct trial with its two-step trial, keeping the partner and the admitted inputs fixed. Whenever the common response is nonzero, their split-to-direct ratio is

$$
\frac{a(T/d)a(d)}{a(T)}.
$$

* [All paths at one nonidentity total](mutual.pdf#page=5) test multiplicativity by comparing two successive steps against their product with the same completing step. Mere multiplicativity permits a separate phase at every prime.
* [Unitary transfer in the same scalar sector](mutual.pdf#page=6) means that mixed height-packet matrix elements against the reference profiles converge to a modulus-one multiplier. With fixed step phases it forces a character to be continuous in the real logarithm. Direct comparisons at $3/2$ and $4/3$ then align the two characters up to a common dilation. Coherent control, the transfer condition and exact normalized readings are substantive hypotheses.
* [Shifted mixed responses](mutual.pdf#page=7) reconstruct the Fourier coefficients of the product of two log-position smears in the marked current. Their joint vanishing detects disjoint supports up to null sets. Once the phases pass, these coefficients can also be computed from the input weights. The estimate is for processed data.
* [Rigid shape](mutual.pdf#page=9) additionally requires the actual profile amplitudes. For compact smears with a common nonzero integral, the first moments propose a shift and the binomial identities for all moments certify it. The earlier polynomial pair gives a quarter of the detector width in the marked chart.

## What the original exchange can do

The [earlier pulse](../fronts/fronts.pdf#page=5) acts on two arithmetic matter systems and a tracial record. With the record unread, a single orientation gives **exactly zero** in the new opposite-arrow test at every strength. This leaves its nonzero diagonal position signals intact. Reversing the roles on a fresh record also gives zero.

With both orientations on the **same** record, take the symmetric sum of the two generators. This uses a second wiring. It is not implied by the original joint steps. The tracial record need never be measured. For $t>1$, put $T=t^3$ and let $P$ impose all route restrictions including $t,t^2,T$. The [second-order coefficient](mutual.pdf#page=14) becomes

$$
c_t=\lambda_t^2 h_t\psi(P)^2\frac{(t-1)^2}{t^4}>0.
$$

At $t=3/2$, with the additional restrictions 2 and 3, $1.816751800\times10^{-10}<c_t<1.816751801\times10^{-10}$. [Six strengths up to 8](mutual.pdf#page=15) certify a positive weighted correlation above $1.579\times10^{-10}$. A [separately restricted 32-state contact](mutual.pdf#page=16) has an analytic response proportional to $\sin^2(\sqrt2\lambda_t s)$, with peak $1.82459\times10^{-7}$ including unused records. The three values describe different quantities.

## What would certify physical coincidence?

[Page 8](mutual.pdf#page=8) gives a sufficient condition. Require all the shifted overlap tests to vanish whenever independently prepared physical profiles have disjoint support. Among real scalar unitary identifications preserving the common dilation, this forces a common position scale up to signs. The statement follows from support preservation and the algebra of multiplication operators. It does not assume a translation generator.

[Pages 10–12](mutual.pdf#page=10) explain the gap. The earlier phase $(\lambda-ik)/(\lambda+ik)$ on both systems changes the physical assignment of the entire experiment. For the unit-integral polynomial probes the difference of their translation invariants $M_0M_2-M_1^2$ changes from zero to $-11/144$ at $\lambda=1$. No physical translation can then relate the two smears. Even a fixed position-local linear mixer can commute with the change while transmitting a detectable signal. Inserting that phase on individual controlled steps with the contact fixed **is** detectable.

[Page 17](mutual.pdf#page=17) separates three individually summed fluctuations, whose signal decays as $n^{-1/2}$, from a composite route measured inside each replica, which keeps the signal. A changing high-label preparation can preserve every fixed finite test while changing the limiting wave. The infinite family has no proven bounded ATG implementation cost. This work does not identify a physical length or derive a physical entropy bound.

## Reproduce

[Python checks](checks.py) · [Recorded output](checks.txt) · [PDF generator](study.py) · [Shared shell and logarithm code](../fronts/check_fronts.py)

| Data | Check |
| --- | --- |
| [Two arms](pair.csv) | Finite-strength bounds using exact rational enclosures |
| [Shared record](contact.csv) · [Sampling](sampling.csv) · [Weights](weights.csv) | Positive second-order responses and interpolation errors |
| [Tower](tower.csv) · [Phases](phase.csv) | Restricted matrix evolution and the route phase defect |
| [Moments](moments.csv) · [Disjoint profiles](support.csv) | Tests of the common change of chart |
| [Shift sum](shift.csv) · [Height sensitivity](heights.csv) | A continuum product transform and a changing preparation |

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8, PyMuPDF 1.26.6 and Linux Liberation and DejaVu fonts. Run in this directory. Numerical quadrature and matrix diagnostics can differ in their last digits on other platforms.

~~~sh
set -eu
d=$(mktemp -d)
cp *.csv "$d"
OPENBLAS_NUM_THREADS=1 python3 -B checks.py > "$d/checks.txt"
for f in checks.txt *.csv
do
    cmp "$d/$f" "$f"
done
python3 -B study.py
~~~

The independent 64-state graph checks stationarity, response signs and route ratios. It does not replace integration on the arithmetic window. The infinite-sector results use the proofs. The baseline revision is `d62ef43`. See [the continuous sector](../../atg/emergence/atg-emergence.pdf#page=5), [marked multiplication](../../atg/marking/atg-marking.pdf#page=3), [the earlier phase ambiguity](../second-cut/second-cut.pdf#page=14) and [the internal representation](../continuous/continuous.pdf#page=3).
