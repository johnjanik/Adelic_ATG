# 01.B · A chiral pulse on a fixed budget

[Eight-page study](budget.pdf) · [Locked protocol](PROTOCOL.md) · [First study](../README.md) · [QFT roadmap](../../../Black_Hole_Information/QFT_BENCHMARKS.md)

**The original 5% tolerance survived in 320 of 320 simulations.** The earlier single-pulse error of 0.382624% was reached in 24 of 320. The preparation limits, source file digest and grading rules were [committed before opening the new pulses](https://github.com/johnjanik/Adelic_ATG/commit/807171c8d4706755bb731d197b89e2df6e494be0). There were 20 fresh pulse shapes and 16 separate count experiments per shape. No averaging across repetitions, selection of good runs or fitting of pulse parameters enters the reported score.

| Data supplied | Median error | Largest error | Below 5% |
| --- | ---: | ---: | ---: |
| Original ideal reader, new pulses | 0.3782% | 0.4454% | 20/20 |
| Finite source with exact outcome probabilities | 0.3757% | 0.4429% | 20/20 |
| **Primary budget** | **0.6110%** | **1.2632%** | **320/320** |
| One sixteenth as many shots | 2.0205% | 4.9830% | 320/320 |
| Sixteen times as many shots | 0.4052% | 0.5804% | 320/320 |
| Discard the imaginary quadrature | 86.9845% | 152.3150% | 0/320 |

The relative error sums the absolute energy density differences with the original weights over 399 cuts. At the primary budget, the paired median increase over the ideal for the same source was 0.244847 percentage point. For 61/320 runs the increase was at most 0.1 point. At sixteen times the budget that count rose to 302/320. [Primary log](results.txt) · [Individual runs](runs.csv) · [By source](sources.csv) · [All controls](sweep.csv)

## What was bought with the budget?

The [arithmetic state](../../../atg/measured/README.md) supplies two-level systems by conditioning on a marked source and its image. The [construction on pages 3–5](budget.pdf#page=3) pairs strings of 6j ordinary doublers and one small-ratio qubit to realize a thermal transition of ratio $2^j(17+2r)/16$. Here $0\le j\le35$ and $0\le r\le7$. The price is replication, a filter that reveals no endpoint and a joint permutation. This gives the required modular frequency and weight ratio. Equality of spatial support with a single large dilation is unnecessary for this instrument.

| Resource per primary reconstruction | What is counted |
| --- | --- |
| Independent raw arithmetic records | At most 2,234,725,171,200, including rejected attempts. The [supply bound](supply.txt) proves shortage probability below $10^{-787}$ using independent trials. This bounds shortage alone. |
| Matched controls | At most 211 conditioned qubits at one contact. Within a [single ATG site](../../../atg/inclusions/atg-inclusions.pdf#page=2) the permutation has height zero. For M separate qubits a sum over the $2^M$ input strings costs at most M bits of common amplitude index per permutation. It need not be a product map. |
| Heralded source gate | Hard limit of $2N$ attempts per setting for $N$ accepted measurements. Four fresh zero flags per attempt. [Exact dyadic dilation](check_gates.py) has amplitude height at most 18, hence at most 36 on density matrices. Its amplitude rank across data versus grouped flags is two. [Gate checks](gates.txt) |
| Binary measurements | $N=2^{18}$ per quadrature per frequency, 150,994,944 accepted outcomes. Two 19-bit counts per frequency, 10,944 bits delivered on success. |
| Classical calibration | The receiver computes the original 16,384-label vacuum matrix. Vacuum, response and phase tables are rounded to 44 fractional bits and first moments to 30. Other numerical calculations use double precision. |

The [source controller](experiment.py) receives the spectral program, while the [reader](readout.py) only receives counts or a failure mark. Both quadratures require calibrated phase control. One common estimate drives all cuts of the original [Gaussian receiver](../receiver.py). The simulation samples independent binomial counts. The resulting entropies estimate the Gaussian model's quantities. They do not measure the native relative entropy of finite qubit algebras.

The ceiling is an experimental choice. The arithmetic principles supply no particular numerical budget. The quoted bounds apply to specified records and operations. They leave open the end-to-end cost of implementing the ambient arrows, joint access, quantum storage, supplying clean flags and learning the vacuum from data. The protocol assumes the selected [continuous representation](../../../atg/emergence/README.md) and the ability to prepare many programmed copies.

## Why precision and phase matter

* Rounding the first moments at each cut to 20 fractional bits gave **11.500%** median error and zero passes. At 24 bits every run passed. Independent signed perturbations of $2^{-20}$ gave **39.225%** median error. The second difference amplifies uncorrelated errors.
* **Exploratory follow-up.** [Forming the centered differences from the same phases](stencil.py) before rounding gives **0.612%** median error at 20 bits and **0.693%** at 16. All runs passed at both settings. This costs three internal streams per probe and cut. It reuses the original counts and fine calibration. [Derivation](budget.pdf#page=7) · [Results](stencil.csv)
* **No compulsory preservation.** [An allowed diagonal expectation](PHASE.md) preserves the trace and reference clock while making all accepted counts fair. Even within the tested family, two pulses with [certified separated targets](phase_control.py) then have identical conditional count laws. At least one has success probability at most one half for any decoder of these records.
* **No distribution-free guarantee.** [Two proofs](OBSTRUCTION.md) show that arbitrary smooth coherent pulses can defeat every receiver using only a fixed finite list of source frequencies or any fixed number of continuum coherent copies. Worst-case expected relative error is at least 100% and worst-case probability of passing is at most 1/399. These examples use unbounded oscillation frequencies. We make no assertion that the source can prepare them under this budget.

A further experiment could require learning the ordered vacuum covariance from the same record allowance as the signal. This would test the largest remaining calibration assumption.

## Reproduction

Run from this directory in a clean copy. Tested with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The PDF generator also uses the [first study's dependencies](../README.md#reproduction). The saved arrays require no pickle. The holdout digest assumes committed LF line endings. Libraries can affect final floating-point digits.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
python3 -B holdout.py
python3 -B collect.py
python3 -B readout.py
python3 -B grade.py > results.txt
python3 -B check_supply.py > supply.txt
python3 -B check_gates.py > gates.txt
python3 -B phase_control.py > phase.txt
python3 -B stencil.py > stencil.txt
python3 -B study.py
~~~

To reconstruct without any source parameters or grading data, run this separate check.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
folder=$(mktemp -d)
mkdir "$folder/reader"
cp ../receiver.py "$folder/"
cp readout.py counts.npz experiment.py "$folder/reader/"
(cd "$folder/reader" && python3 -B readout.py)
cmp "$folder/reader/predictions.npz" predictions.npz
~~~

[Detector counts](counts.npz) · [Predictions](predictions.npz) · [Reserve margins](supply.npz) · [Ideal profiles](ideal.npz) · [Study generator](study.py)
