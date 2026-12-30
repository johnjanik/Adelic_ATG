# Who powers the arithmetic exchange?

[Manuscript](routing.pdf) · [LaTeX source](routing.tex) · [Verification code](check_routing.py) · [Figures](figures.py) · [Recorded checks](checks.txt)

This study follows the [internal reference question](https://github.com/johnjanik/Adelic_ATG/blob/2d76d174af6db1c3e2bb5b1d440bdeb6ebce33e2/Black_Hole_Information/internal-reference/internal-reference.pdf#page=23). It distinguishes the existence of a conserving local interaction from its selection by the arithmetic preparation.

## Main results

* An exact transfer of the measured control between one biased and one tracial label costs $\log(2)/6$ on a fresh active pair. The forward route can return the borrowed modular energy. The first field contact still has its own debit.
* When every routing operation conserves the unperturbed joint modular generator, stationary supplies cannot restore the original ratio-two signal. A ratio-four transition can give a different, very small first-order signal.
* With $N$ independent additional full triples pulsed at strength $s$, the sharp order for a fixed fraction of the original slope is $N\asymp s^{-2}$ in the comparison described below. Even self-supplied coherence costs modular energy in the incoming preparation. The best coefficient remains open.
* A modified contact pairs each signal move with an opposite supply transition. A four-state register can drive both passes with a static Hamiltonian. Relative modular flow implements this path with a second faithful state. Different timing states have the same reduced matter and probe density.

The measured change compares opposite orientations of the clock at a separately calibrated positive strength. At each fixed supply size the original derivative still vanishes. The large-supply limit compares a sequence of experiments. These results assume known coherent marked operations and an interaction at a common address. No physical energy or optimal ATG height for the complete apparatus is derived.

## Reading guide

| Pages | Question |
| --- | --- |
| 1–4 | Which record and signed derivative are being measured? |
| 5–7 | What is the exact two-label cost curve and how much energy returns? |
| 8–11 | Can a stationary reservoir, a harmonic or one coherent qubit supply the missing phase? |
| 12–13 | Why is the dominant ratio 3/2 ineffective by itself, and how many spares are necessary? |
| 14–19 | How do sequential and simultaneous conserving interactions use the pulse? |
| 20–23 | Can the contacts also conserve modular energy, with no pure timing register? |
| 24–26 | How large are the signal and the resource coefficients? |
| 27–28 | What does Tomita–Takesaki theory provide, and what remains a dynamical choice? |

## Reproduce

Run in a writable copy with Python assertions enabled. The program rewrites four CSV tables. The vector figures are included.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_routing.py --plot > rerun.txt
cmp checks.txt rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode routing.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode routing.tex
```

The recorded run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and TeX Live with Palatino, Helvetica and Courier. Plotting uses Liberation Sans with Vera as fallback. Last numerical digits may vary by platform. Run `python3 -B figures.py` separately to rebuild the charts from the tables.

| File | Interpretation |
| --- | --- |
| [ledger.csv](ledger.csv) | Baseline and running energy changes at 33 routing angles with a finite test probe whose turn is 0.53 radians. |
| [curvature.csv](curvature.csv) | Partial lower and upper sums in units of $10^{-30}$ through each numerator cutoff. Add the tail column to either upper bound. Odd refers to $(-1)^{v_2(q)+v_3(q)}=-1$. |
| [supply.csv](supply.csv) | Scaled amplitude, sequential visibility, nonnegative lower bound for the magnitude of collective visibility, paired contact, preparation cost and necessary upper bound on visibility. |
| [limit.csv](limit.csv) | An isolated ratio-two pulse as a finite check on the asymptotic calculation. The full source result is proved on pages 15–17. |

The code reuses the series' integer shell enclosures and oscillator normalization. It also checks the signed harmonic, the actual coherent field readout on finite probes, the polar decomposition by charge blocks, the full four-level path and four relative modular clocks. These finite tests supplement the general arguments in the paper.
