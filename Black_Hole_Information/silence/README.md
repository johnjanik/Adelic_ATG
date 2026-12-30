# Can an equality detector keep silence?

[Study](silence.pdf) · [LaTeX source](silence.tex) · [Previous pairing question](https://github.com/johnjanik/Adelic_ATG/blob/740ae74b7f98b0216d6d5455ac0c0520623abfaf/Black_Hole_Information/pairing/pairing.pdf#page=24) · [Matrix checks](check_silence.py) · [Modular tests](phase.py)

**The original pulse supplies the equality test and an experiment to verify silence.** Choosing a coupling that protects all orientations still needs justification. Both the sum and the difference of opposite return paths conserve reference energy. The difference reveals the orientation.

## What the construction does

On $2r$ active records with $r$ upper levels, fix a pivot $h$ and use $D_{hj}$ for the projection onto unequal levels. In the [eight-position detector](silence.pdf#page=5) the signed shifts $L_j$ anticommute. Since $\sum_j D_{hj}=rI$, the generator $K=\sum_j D_{hj}\otimes L_j$ satisfies $K^2=-rI$. Reading the pointer before and after the interaction gives a scalar return at every duration. Eventual detection of partner $j$ implements $R\mapsto D_{hj}R D_{hj}/r$.

The [rational construction](silence.pdf#page=8) averages $103/48$ rotations to match all six records, accepting the last pair directly. This excludes preparation of the active sector, [spare records and initial measurements](silence.pdf#page=12). The proof that [eight positions are minimal](silence.pdf#page=9) assumes resolved real signed shifts, every starting position, the specified partner ports and either coherent hits or reciprocal probabilities. At that minimum the five shifts extend to an octonion multiplication table. A physical geometry would require further evidence.

## What can be certified?

| Observation | Inference and scope |
| --- | --- |
| [Same spectra and position transition probabilities](silence.pdf#page=14) | A hidden neutral bit can still learn the orientation perfectly on a visible return. With all three pairs tested, the example lowers the weak-pulse modular rate to three quarters and the probability at the ideal transfer time to about 0.622. |
| [Unchanged mean pivot exchange after silence](silence.pdf#page=17) | For a word-preserving operation on the marked sector with $x>0$, the whole silent map is scalar, including on entangled inputs. A fractional deficit $\delta$ bounds the squared trace distance of any two hidden records by $65\delta$ on twenty words at common silence probability. |
| [Unchanged exchange after eventual success](silence.pdf#page=19) | This also forces scalar silence for the stated memoryless retries with uniform hit effects and a nonzero return probability. |
| [One lossless phase flip](silence.pdf#page=21) | For a word-preserving channel conditioned on a common silence probability, preserving relative entropy for the pivot phase flip is equivalent to leaving no information in the full environment. Agreement on one modular position orbit is equivalent as well. Both allow diagonal phases. |
| [Using only equality comparisons](silence.pdf#page=25) | This protects a word and its global complement. It still permits a record of relative orientation between pairs. |

The exchange must be calibrated to the original marked phase. Its deficit must be $o(s^2)$ for vanishing relative loss as the pulse strength $s$ tends to zero. The separate entropy criterion for hidden distinguishability needs an absolute loss of $o(s^4)$ in nats. Neither preservation requirement follows from the product pulse.

## Reproduce

Run from this directory in a writable copy with assertions enabled. Keep the [prior Haar mass bounds](../pairing/marks.csv) in the sibling folder. The archive includes that table.

~~~sh
export OPENBLAS_NUM_THREADS=1
for f in ports supply witness phase
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B check_silence.py --plot > run.log
cmp run.log checks.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode silence.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode silence.tex
~~~

The reference run used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. Last digits of numerical residuals may vary with libraries. The figures use Liberation Sans with a Vera fallback.

| Script | Outputs |
| --- | --- |
| [ports.py](ports.py) | [Exact counts](ports.txt), [signed permutations](shifts.csv), [rational amplitudes](rational.csv) |
| [supply.py](supply.py) | [Means](supply.txt), [pointer availability](availability.csv), [one-read contrast](readout.csv) |
| [check_silence.py](check_silence.py) | [Matrix residuals](checks.txt), [silent records](silence.csv), [clock comparison](clocks.csv) |
| [witness.py](witness.py) | [Checks](witness.txt), [exact resistance bounds and numerical saturation](witness.csv) |
| [phase.py](phase.py) | [Checks](phase.txt), [symbolic spectrum](spectrum.csv), [sixty comparisons](phase.csv) |
| [figures.py](figures.py) | [Path cancellation](paths.pdf), [hidden records](hidden.pdf), [modular transfer](transfer.pdf) |
