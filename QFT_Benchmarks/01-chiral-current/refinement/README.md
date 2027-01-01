# 01.G · Refinement of arithmetic boundary records

[Research note](refinement.pdf) · [Source](refinement.tex) · [Checks](checks.txt) · [Previous study](../overlaps/README.md) · [Chiral current](../README.md)

**ATG's asymptotic tensor comparison leaves the entropy response undetermined.** Exact conversions, agreement at a common cut and retention of every previous label can coexist with zero, correct and double responses. A growing construction does achieve the chiral target with the original product reference when the measurement and the assignment of depths are chosen.

## A test of the missing comparison

At each fixed resolution, let $m_x(i)$ be the number of uniform boundary microstates with label $i$ at cut $x$. Let $r_x(i)$ be its resolved rational reference eigenvalue after clearing denominators. Use the same labels at both cuts. Form

$$
u_i=m_y(i)r_x(i),\qquad v_i=m_x(i)r_y(i).
$$

Write $C(u,v)$ for two copies of the same microscopic pair, drawn from the two lists with matching visible label and counted with unit weight. Its matrix is an identity of size $u\cdot v$. In this finite model the condition

$$
C(u,u)\otimes C(v,v)\preceq_{\mathrm M} C(u,v)^{\otimes 2}
$$

is equivalent to the correct entropy response for every input distribution. Flattening rank forces equality in Cauchy–Schwarz, so the ratio $u_i/v_i$ is constant. Any multiplicity common to both cuts cancels. Projection always gives the opposite comparison. The open physical question is whether arithmetic matter supplies this direction on independently specified records at every fixed resolution.

## Results and scope

| Test | Result |
| --- | --- |
| [Positive single-site encodings and two sites sharing every symbol](refinement.pdf#page=3) | Exact witnesses on every power give different responses. The two-site maps allow signed entries. |
| [Arithmetic residues](refinement.pdf#page=5) | All old digits are retained. The counting entropy depends on the visibility lag. The entropy using inherited Haar trace stays fixed. |
| [Exact ranks and stability](refinement.pdf#page=6) | At 256 flags the agreement comparison costs about $3.46\times 10^{-8}$ bits per block while the error is 0.49934 bits per flag. With only one tilted flag a quarter-bit discrepancy survives sublinear resampling height. These are sequences of changing formats. |
| [Two marked arithmetic weights](refinement.pdf#page=9) | On 192 cells signed maps and their inverses have height zero and preserve both weight vectors and the sign readout. Reversible quantum channels preserving the full trace state would instead keep trace entropy constant. |
| [Growing preparation in the original Haar corners](refinement.pdf#page=11) | One selected stress measurement gives nested readouts in a product of arithmetic factors. The error is $O(1/T)$ for bounded second moments using $O(T^2)$ sign copies. The same abstract data allow opposite signs or zero gain. |
| [Numerical control](refinement.pdf#page=15) | At radius 32 an illustrative distribution gives 0.4999999962 bits against a target of 0.5. This design needs 91,014,114 sign copies, evaluated by conditional means. |

The last construction retains a measured classical label in the limit. Its stress window, calibration, conditional draws and generally nondyadic thresholds remain chosen. No full linear-height ATG implementation or geometric area law has been obtained.

## Follow-up

The [matched-pair study](../matched-pairs/README.md) tests the proposed comparison on the original arithmetic levels. It also constructs a separate preparation using only level comparisons and controlled exchanges on measured records.

## Reproduce

Use Python with NumPy, SciPy and ReportLab, and a LaTeX installation with pdfLaTeX. Keep [corner.py](../overlaps/corner.py) and [arithmetic_check.py](../entropy/arithmetic_check.py) at their sibling paths. From this directory run

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for step in maps collision native
do
    python3 -B "$step.py"
done > checks.txt
python3 -B figure.py
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error refinement.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error refinement.tex
~~~

- [maps.py](maps.py) checks [fixed encodings](fixed.csv), signed restrictions, dyadic Schmidt vectors and [residue orbits](orbits.csv).
- [collision.py](collision.py) checks the relative comparison, [binomial counts](collision.csv) and [rare event control](rare.csv) using exact integers or fractions before taking logs.
- [native.py](native.py) verifies the signed transports, integrates the depth flags and checks the [conditional majority construction](native.csv).
- [figure.py](figure.py) draws the [two numerical controls](experiments.pdf). The footer in the research note identifies the numerical inputs.
