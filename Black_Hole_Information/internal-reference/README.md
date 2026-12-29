# Can an unchanged record restore a signed signal?

[Manuscript](https://github.com/johnjanik/Adelic_ATG/blob/main/Black_Hole_Information/internal-reference/internal-reference.pdf) · [Source](internal-reference.tex) · [Verification code](check_reference.py) · [Figure code](figures.py) · [Recorded run](checks.txt)

This follows the [calibrated modular state study, p. 26](https://github.com/johnjanik/Adelic_ATG/blob/7b6feaf41b9758fbffa59ccb138556154689a633/Black_Hole_Information/tangent/tangent.pdf#page=26). The unknown sign may vary from trial to trial. The construction uses the same position twice within each trial and never identifies the digit responsible.

## What changes the answer?

A diagonal reference has no information about the sign by itself. A controlled flip first moves the signal into the correlation between two arithmetic labels. Swapping those labels lets the same contact act on both at a fixed address. Their measured product has the original signed slope, even when each marginal has zero slope. The reference remains maximally mixed after encoding. The intermediate swap can change the modular state.

| Experiment | Result | Pages |
| --- | --- | --- |
| Passive copies | A fair common sign erases the reduced derivative. | 2–4 |
| One extra arithmetic triple | An isolated part with probability above 0.2198% stays exactly unchanged under the pulse. A finite test works to first order on about 0.8713%. | 5–7 |
| Encoded labels and a stable common sign | The ideal product recovers the entire slope on the selected pair. The original field probes recover a small nonzero derivative. | 8–11 |
| Programmable field reflections | The contact can be restored as an operator on the available branch, returning the reference. | 12 |
| Weak coupling, modular conservation, or independent resets | There are separate limits on how the comparison can work. | 13–14 |
| Unknown common continuous phase | One maximally mixed label retains half the slope in the specified encoding class. With a clean protected bit and controlled reflections the entire slope is accessible. | 15–17 |
| Three identical spare records | Permutation symmetry supplies an exactly tracial conditional label with finite joint mark operations. Its selection probability can vary at higher orders. | 18–19 |
| Every downstream operation twists together | A common conjugation of the entire apparatus defeats recovery. | 20 |
| Availability and field amplitudes | The two kinds of resource limits and field numbers include unsuccessful branches where indicated. | 21–23 |

The positive result requires known coherent permutations relative to the source and a repeatable local contact. The presence of a reference subsystem does not force the apparatus to use it. No work or energy budget is derived for the full protocol.

## Reproduce

Run with assertions enabled in a writable copy. The script regenerates the tables. Both vector figures are included.

```sh
python3 -B check_reference.py > rerun.txt
cmp checks.txt rerun.txt
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode internal-reference.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode internal-reference.tex
```

`python3 -B check_reference.py --plot` combines the checks and figure generation. The recorded environment used Python 3.12.14, NumPy 2.3.5, ReportLab 4.4.9 and TeX Live with Palatino, Helvetica and Courier. The plotting script uses Liberation Sans on Linux when available, with Vera as a fallback. Last digits can vary across platforms.

| Data | Meaning |
| --- | --- |
| [availability.csv](availability.csv) | Lower witness for at least one isolated reference and baseline availability for the finite selector. Each row counts spare triples. |
| [response.csv](response.csv) | Signed derivatives for each contact and six gains. Witness entries use the lower bound on the reference probability. |
| [labels.csv](labels.csv) | Bare, passive, shared and reset values for a finite pulse at 33 phases. |
| [modular.csv](modular.csv) | Twenty-four circuits with four swap angles each. The averaged trace norm ratio is compared with the modular commutator bound. |
| [ranks.csv](ranks.csv) | Common continuous phase, matched dimensions and optimal fractions for one to 256 labels. |

The code adapts the earlier arithmetic shell bounds and oscillator quadrature. Additional assertions check the one- and two-probe algebra, the phase restriction and protected flag, the three-copy permutation subsystem, and explicit optimizing permutations for up to eight labels. The general claims rely on the proofs in the manuscript.
