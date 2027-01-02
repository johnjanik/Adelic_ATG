# 01 · Reading a chiral pulse

[Eight-page study](chiral-current.pdf) · [Protocol](PROTOCOL.md) · [All QFT benchmarks](../README.md) · [Roadmap](../../Black_Hole_Information/QFT_BENCHMARKS.md)

**The held-out numerical test passed.** The 64-probe receiver estimated the energy density of an asymmetric coherent pulse with **0.382624% weighted absolute error** across 399 interior cuts. The target was below 5%. Two small negative estimates were retained. This measures recovery from synthetic ordered moments in the [selected continuous representation](../../atg/emergence/README.md).

## What the receiver saw

[Commit 5360fb4](https://github.com/johnjanik/Adelic_ATG/commit/5360fb47d70e7fd7448cc7bb22eb5f2a12f930c0) fixed the estimator, pulse-file digest, primary settings and scoring rule before the independently prepared pulse was opened. The sign pattern and family of profiles were known in advance. The specific parameters and reference density were withheld.

1. [Prepare](prepare.py) a single coherent source across 401 cuts. Its Fourier data in log position generate a calibrated ordered vacuum matrix and first moments of the translated Laguerre probes. The [record file](records.npz) contains these observations, the cut locations and a noise parameter.
2. [Read](readout.py) those records without the source file. The [receiver](receiver.py) computes relative entropy in each finite Gaussian probe algebra from the symplectic spectrum. It estimates the density by differencing those relative entropies in the physical cut coordinate $a$, with $D''(a)=2\pi\mathcal E(a)$ as the normalization. No integral of the spatial stress enters inference.
3. [Score](audit.py) the [predictions](prediction.csv) against $\pi |f'(a)|^2$ from the [disclosed pulse](pulses.py). The [reference](grading.csv) also compares the discrete readout with the full right-half-line modular integral. The maximum absolute entropy discrepancy on the grid was 0.01276 nats.

The input covariance includes the prescribed added noise in the entropy calculation. It is a deterministic regularization. The benchmarks use exact simulated moments in the Gaussian fluctuation limit, with no finite-shot sampling.

## What else passed and where it failed

| Check | Result |
| --- | --- |
| [Two interval calibrations](calibration.csv) | The polynomial and sine spectral answers were within $3\times10^{-9}$ nats of $\pi/3$ and $\pi/3+133/(144\pi)$ respectively. These use the interval modular spectrum separately. |
| [One-mode fair sign](sign_control.csv) | Mixing preserves excess occupation. Halving the amplitude from 0.01 to 0.005 divides branch relative entropy by 4 and mixed relative entropy by 15.989. Both Fock cutoffs agree. |
| [Resolution and noise](sensitivity.csv) | At fixed bandwidth one bin per octave gave 99.28% error, eight gave 0.383%. Twelve probes failed badly. Some finer grids gave larger errors. |
| [Individual means](means.csv) | The highest probe at $a=1$ missed its approximately zero spatial answer by 0.002478 at the primary resolution. Profile accuracy does not certify each probe. |

For the sign mixture the one-mode density matrices are mixed before taking the logarithm. A Gaussian formula applied just to the averaged first moments would give a false zero. The [field theorem](../../Black_Hole_Information/modular-response/README.md) gives suppression of the quadratic term at a fixed cut. The finite-mode calculation cannot establish a field-wide fourth-order bound.

## What the missing entropy measures

The [entropy study](entropy/README.md) identifies the missing term in the fair-sign control as a limit of von Neumann entropy differences. In a centered Gaussian mixture at variance 0.0001, the weighted profile error was 90.75% using relative entropy alone and 0.383% after restoring the entropy change. The [signed perturbation](entropy/entropy.pdf#page=7) tests a proposed geometric entropy response without assuming an area coefficient.

## Does restriction give a second law?

The [nested entropy study](second-law/README.md) places one signal among reference copies. The loss of information about its position increases to the relative entropy drop, including the change in matter entropy. A [pair of obstructions](second-law/second-law.pdf#page=10) limits proposed geometric explanations.

## Can the field axioms produce boundary entropy?

The [boundary study](boundary/README.md) gives a shared arithmetic register that reproduces the compensation. A pulse beyond both cuts rules out an explanation confined to the intervening matter. A collective signed perturbation recovers transverse fractions for a uniform probe, with a nonuniform control through 96 residue cells.

## Does a third cut select the record?

The [overlap study](overlaps/README.md) compares the same intermediate states and modular phases across multiple paths. Three cuts constrain the count ratios while leaving their dependence on the local labels free. A separate entropy test selects the reference ratios in a connected spectral model.

## Does refining the arithmetic boundary fix its entropy?

The [refinement study](refinement/README.md) finds exact ATG conversions that keep the shared record while changing its entropy response. A conditional rank test fixes the ratios at each fixed format. A growing family in the original arithmetic corners can reproduce the chiral target with a chosen calibration.

## Can the original pulse convert matched microscopic pairs?

The [matched-pair study](matched-pairs/README.md) identifies a missing microscopic record, derives a conditional modular resonance test and recovers the binary entropy response using feedback on two independent banks. The arithmetic pulse leaves the choice of feedback open.

## Can agreement arise without scheduling each comparison?

The [autonomous alignment study](autonomous-alignment/README.md) finds different thresholds for entropy recovery and complete removal of opposite disagreements. It prices the information required to preserve the original record and tests how a fresh pulsed pair can bias a neutral contact.

## Can the pulse replenish the reservoir?

The [shared-arm study](replenishment/README.md) constructs neutral coherence from two copies of the original interaction sharing one trace arm. Repeated encounters with fresh equilibrium partners exhaust that arm. A separate rate theorem bounds the supply for collective comparison.

## Does arithmetic time provide a stationary information supply?

The [stationary flux study](flux/README.md) derives trace position statistics from a particular sampling of adelic scale motion and gives a quantum doubling test. A shared middle arm can sustain a neutral signal of either sign when the incoming records carry a three-record correlation.

## Can overlapping regions generate the three-record current?

The [three-record study](three-record/README.md) proves uniqueness of equilibrium under full modular invariance on two overlapping regions. It gives a linear test of the hidden sign using the joint clock and a fixed pair interaction that produces a stationary signal with a renewed auxiliary spin.

## Can the original pulses supply polarization and transfer it to order?

The [marked interaction study](marked-transfer/README.md) computes a phase around a four-arm square and derives a two-qubit response on thirteen arithmetic states. A repeated source in the full adèles sends the middle arm toward unbounded finite-place denominators.

## Can a closed system retain stationary quantum information?

The [valuation study](valuation-flow/README.md) lifts all three arms of one marked pulse, proves a stationary limit on a noncommuting algebra, and certifies three-party entanglement. It distinguishes this readout from a compact detector and from delivery to fresh systems.

## Can a frame follow the moving valuations?

The [relational frame study](relational-frame/README.md) tracks two modular displacement coordinates with 49 bits per triple while preserving a stationary entanglement witness. The full pulse has positive energy on its configuration graph. Exact conservation of a sum of separate semibounded arm energies forces each term to be conserved individually.

## Can overlapping regions exchange positive energy?

The [regional current study](regional-current/README.md) uses the denominator depth at seven as a moving reference for the depth at three. The stationary readout carries a positive current and retains a Bell pair. The exact pulse energy extends outside every fixed neighborhood, with a controlled error for finite regions.

## Does a causal cone emerge at long wavelengths?

The [long-wavelength study](long-wave/README.md) bounds the effect of distant marks uniformly as the detector widens. The current survives and the pulse has a sharp finite propagation speed. Its full front fails a quadratic metric test. Near zero energy the rescaled velocities approach an ellipsoid, while the original speeds vanish. A graph wave equation realizes that ellipsoid as a cone under a different evolution.

## Arithmetic cost and the finite experiment

The [earlier integral](../../Black_Hole_Information/null-bound/README.md) used all 5,100,019 primitive labels through numerator 4,096. With the same 64 probes, the real covariance on that band has condition number at least $2.35\times10^{31}$. The [proof and alternative weights](chiral-current.pdf#page=5) explain why the main test uses a sparse, much wider set of ratios. The 16,384 rational labels reach nearly $2^{2048}$. Normalizing rare sources in the calculation does not demonstrate affordable preparation. Half-line localization refers to continuum probe functions. The finite grid need not give exact local inclusions.

The [fixed-budget follow-up](budget/README.md) uses replicated low-ratio transitions, a supplied vacuum and two finite counts per frequency. All 320 simulated reconstructions across 20 fresh pulses passed the 5% test. The median error was 0.611%. The [phase control](budget/PHASE.md) shows why the arithmetic clock alone cannot guarantee this performance. The cost of learning the wide-band vacuum from data is open.

## Reproduction

Use Python 3.12, NumPy and SciPy for the calculations. The PDF also uses ReportLab, Matplotlib, PyMuPDF and Liberation and DejaVu fonts in the Linux system font directory. Run inside this folder. To check the prediction with no pulse file accessible to the reader, copy just the following three files into a fresh directory.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
cp receiver.py readout.py records.npz "$d/"
(cd "$d" && python3 -B readout.py)
cmp "$d/prediction.csv" prediction.csv
~~~

To regenerate the records, predictions, controls and paper, run the following in a copy of the folder. The pulse digest assumes the committed LF line endings. Linear algebra libraries can change the last digits.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
python3 -B pulses.py
python3 -B prepare.py
python3 -B readout.py
python3 -B audit.py > audit.txt
python3 -B controls.py > controls.txt
python3 -B sign_control.py > sign_control.txt
python3 -B study.py
~~~

[Score log](audit.txt) · [Calibration checks](controls.txt) · [Sign control](sign_control.txt) · [Study generator](study.py) · [Coherent relative entropy](https://arxiv.org/abs/2012.14401)
