# Preparing arithmetic observables

[Research note 42](atg-preparation.pdf) · [Offline experiment](prepare.html) · [Calculator](prepare.py) · [Finite checks](check_prepare.py) · [Source](atg-preparation.tex)

**There is a preparation that cancels every common phase. The geometry still permits other preparations.** This answers the question left by [Dirac energy and variation under prime shifts](../variation/README.md).

## The experiment

Measure the same finite self-adjoint marked sum $Y=\sum_q c_qw_q$ on two copies. Keep the stationary part under simultaneous arithmetic modular time. A product of labels $q,r$ survives exactly when $qr=1$, so self-adjointness gives

$$
\mathcal E_0(Y\otimes Y)=\sum_q|c_q|^2 W_q,\qquad W_q=w_q\otimes w_{1/q}.
$$

The coefficients are nonnegative even for complex input phases. On one copy a coherent return to the prepared control state gives the related success operator $\sum_q|u_q|^2w_q$. The two constructions use different observables. Measuring a single randomly rotated product reproduces the average mean, but can give the wrong fluctuations.

Use the arithmetic state $\psi$ on the first arm and the trace $\tau$ on the second. The restriction of $\psi\otimes\tau$ to the stationary algebra has modular action $W_q\mapsto q^{-it}W_q$. Using $\psi\otimes\psi$ for readout there stops the clock.

**The converse uses independence.** Among faithful normal states on this algebra, specifying the first arithmetic position law, independent position records and the original clock on every $W_q$ uniquely determines that mixed readout. Keeping both individual laws without independence permits an undetected correlation between the unit signs at three. The correlation is visible in a joint position test.

## What to try

Download [prepare.html](prepare.html) and open it in a browser. It works offline.

| Experiment | Setting | Prediction |
| --- | --- | --- |
| Pointer | Set the mixing angle to 45°. Switch the phase from 0° to 180°. | Success stays at 0.268763. The marked reading changes from +0.069814 to −0.069814. |
| Paired observables | Give each exponent at three a phase of 180°. Set the scale to 16,384. | Normalized variation is about 0.600727 on changing one arm and 0.000031 on changing both. |
| Source loss | Shift by $243/256$. Change the residual power from 0 to 0.50. | The limiting overlap decreases from 0.924813 to 0.181522 with every amplitude still nonnegative. |

## Results and scope

| Pages | Result |
| --- | --- |
| 2–5 | The stationary projection, the mixed modular state and polar shifts. The normalized label spaces are equivalent. A state-preserving unital completely positive decoding of the specified raw arrows is impossible. |
| 6–12 | The paired heat amplitudes have the law of a walk conditioned to return. Its normalized variation vanishes with the correct gains. The fluctuation limit recovers the ordered covariance and chiral net of [Note 38](../emergence/README.md). |
| 13–19 | The norm of a finite marked polynomial is its character supremum. A positive detector can have a negative marked coefficient. The same instrument admits opposite signs even when its nonselective channel is reversible for the arithmetic state. |
| 20–23 | Exact success probability for a vector target, optimal limiting fidelity at a prescribed success floor, and a failure of approximate calibration on idle inputs. These results use internal Kraus operators. |
| 24–27 | Leaving any fixed positive power of the source probability in the indicated heat packets gives zero real-log continuous part, even with positive amplitudes. Two-prime measurements illustrate the effect. |
| 28–30 | The original clock determines a readout up to a central density. Independent positions with the first law specified remove that freedom. |

The construction assumes the usual rules for quantum measurements. It does not derive those rules from ATG, require that both arms implement the same signal, select a heat law or prove that preparing the entire experiment is free at separated prime sites. The continuous sector appears in the fluctuation representation. The original arrow span still has zero continuous part. The analytic results have not been independently peer reviewed.

## Reproduce the numbers

Use Python 3.10 or later in this directory. The calculator and checks use the standard library.

~~~sh
python3 prepare.py pointer --theta 45 --phase 180
python3 prepare.py pair --phase 180
python3 prepare.py loss --delta .5 --shift 5
python3 prepare.py loss --delta .25 --shift 12 --s 4096
python3 check_prepare.py
~~~

Angles are in degrees. The shift option is the exponent of three, chosen from 1, 5, 12 and 41. Each selects the rational given on page 27. The residual power is zero or between 0.05 and 1. The scale ranges from 1 to 16,384.

The examples use jumps at two and three with source rates computed from the full adelic section formula, truncated through depth $\log128$. The Poisson sums keep counts within $13\sqrt{m+1}+30$ of their mean $m$, rounded outward and clipped at zero. The two-prime return probabilities are squared and normalized separately. The residual limiting overlap uses $|v_3(q)|\le700$ and the denominator from the same cutoff. The fully compensated limit uses the interval formula. Numerical agreement tests finite calculations only.

The figure is already included. To rebuild it, install ReportLab. To rebuild the note use pdfLaTeX with the Palatino and Helvetica packages.

~~~sh
python3 curves.py
pdflatex -halt-on-error atg-preparation.tex
pdflatex -halt-on-error atg-preparation.tex
~~~
