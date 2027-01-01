# 01.D · Does entropy increase under arithmetic restriction?

[13-page study](second-law.pdf) · [Proof source](second-law.tex) · [Checks](checks.txt) · [Previous entropy calculation](../entropy/README.md) · [Chiral current](../README.md)

**An entropy law follows for a fixed nested experiment. Its gravitational interpretation remains open.** The experiment restricts the same input and reference from $M_a$ to $M_b\subset M_a$. It has a direction of access. No physical horizon or elapsed time is assumed.

## How to obtain the correction using copies

Place one perturbed record among $n-1$ reference records and forget its location. At each cut $x$, let $B_{x,n}$ be the entropy of this mixture minus the entropy of $n$ reference copies. Let $\Delta S_x$ be the change of von Neumann entropy from the reference at this cut. The difference $\chi_{x,n}=B_{x,n}-\Delta S_x$ is the Holevo information about the position.

As the number of positions increases, the loss of this information on restriction increases from zero to

$$
\chi_{a,n}-\chi_{b,n}
\ \uparrow\ D_a-D_b
=\Delta S_b-\Delta S_a+\mathcal K_a-\mathcal K_b\ge 0 .
$$

Here $D_x$ compares the perturbed state to its reference and $\mathcal K_x$ is the change in one-sided reference modular energy. In particular $B_{a,n}-B_{b,n}$ converges to the needed correction. The information limit requires finite $D_a$. Separating the terms requires finite entropy differences. The study uses the [mode limit](../entropy/entropy.pdf#page=4) on the selected type III field. It assigns no absolute local density-matrix entropy there.

## Five checks on the interpretation

- [Pages 2–4](second-law.pdf#page=2) prove the finite and limiting inequalities, with an error bound for dominated states. They distinguish replication cost from the cost of measuring entropy. The replica experiment is available once the copies and joint comparison are chosen.
- [Pages 5–7](second-law.pdf#page=5) give the criterion for matter entropy excess alone. The trace expectation must preserve the reference when the trace is an allowed input. In finite matrices the modular correction is unique among affine changes vanishing at the reference and working for all inputs. The inequality admits other nonlinear corrections.
- [Pages 8–9](second-law.pdf#page=8) treat the selected half-sided family. A rate formula using [Faulkner's Theorem 1](https://arxiv.org/abs/2611.11920v1) gives uniform convergence of replica rates away from the first cut. The proof of the sign is independent of that preprint.
- [Pages 10–11](second-law.pdf#page=10) show why two simple candidates fail. The entire intervening matter state can remain vacuum while the exterior entropy changes linearly. Even a global bounded observable fails as an exact correction on mixtures with a mean energy bound and arbitrarily strong rare branches.
- [Pages 12–13](second-law.pdf#page=12) test a nested pair of current modes and specify a test for any independent geometric mechanism. Matter entropy excess changes sign upon reversing a sufficiently weak shear. The corrected increment remains positive for both signs.

## Results in nats

| Experiment | Matter increment | Correction | Gain |
| --- | ---: | ---: | ---: |
| [Two doubling records](blocks.csv), discarded record maximally mixed | −0.056633 | 0.115525 | 0.058892 |
| [Replica experiment](powers.csv), same signal and 65,536 positions | −0.056633 | 0.115524 | 0.058891 |
| [Chiral shear](current.csv), strength −0.0001 | −3.23300 × 10⁻⁶ | 3.29783 × 10⁻⁶ | 6.48287 × 10⁻⁸ |
| [Chiral shear](current.csv), strength +0.0001 | 3.29753 × 10⁻⁶ | −3.23270 × 10⁻⁶ | 6.48282 × 10⁻⁸ |

The second row uses the finite mixture correction. Other rows use modular expectations. The [small ensembles](slots.csv) include noncommuting inputs. The Gaussian probes are genuinely nested by discarding a mode. None of the computations estimates geometric area.

## Is the compensation the entropy of a physical boundary?

The [next study](../boundary/README.md) constructs a shared register, tests its dependence on the retained labels and proves restrictions on local, finite and stationary boundary proposals.

## Reproduce

Use Python with NumPy, SciPy and ReportLab. This run used versions 2.3.5, 1.17.0 and 4.4.9 respectively. Building the study uses pdfLaTeX. From this directory run the following commands.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
for job in blocks slots current
do
    python3 -B "$job.py"
done > checks.txt
python3 -B figure.py
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape second-law.tex
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape second-law.tex
~~~

[blocks.py](blocks.py) uses matrix logarithms and spectra. [slots.py](slots.py) checks explicit tensor mixtures through four positions and groups binary words by weight for large powers. [current.py](current.py) computes current covariances at two quadrature resolutions. [figure.py](figure.py) reads the resulting tables to draw [the comparison](checks.pdf). The PDF footer identifies the committed numerical inputs.
