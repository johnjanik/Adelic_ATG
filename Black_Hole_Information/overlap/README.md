# Can overlapping modular clocks fix the phase?

[Read the 22-page study](overlap.pdf) · [LaTeX source](overlap.tex) · [Reproduce the calculations](check_overlap.py) · [Previous routing study](https://github.com/johnjanik/Adelic_ATG/blob/b9e8ed4be756ab3749b5aad1cf8e3e3ba6aa5bc4/Black_Hole_Information/routing/README.md) · [Program index](https://github.com/johnjanik/Adelic_ATG/blob/main/Black_Hole_Information/README.md)

**Finding** · The current arithmetic model permits exact agreement of relative modular flows on every overlap of complete cells both when the original signed response survives and when it vanishes. A particular coherent intersection does select the aligned exchange. The arithmetic data have yet to determine that intersection.

## What agrees?

Use the same reference and perturbed states in both regions. First form the relative modular action of each region. Apply both actions to the same shared observable and compare their images in the joint algebra. Restricting both states to the intersection *before* forming the actions would give automatic agreement.

The hidden sign $\chi$ acts on each of two contacts. The exchange between them sends $|01\rangle$ to $b|10\rangle$ and $|10\rangle$ to $\bar b|01\rangle$. For the marked input tangent, independent of the hidden choice, the retained signed response is $v=\operatorname{Re}\mathbb E b$. The aligned law uses $b=1$. Conjugating the entire apparatus gives $b=\chi$, with $v=0$ for a fair sign.

## The decisive test

Use one region that retains the timing coherence of the exchange between levels 1 and 2, and another region without timing information. Suppose they share the marked sum $B=(X_L+X_R)/2$ of the two label transitions. In the normalized middle block, when the hidden digit is retained in the algebra, the mean squared discrepancy is

$$
\varepsilon^2(t)=\sin^2(\kappa t)(1-v).
$$

The two equilibrium states determine $\kappa$ once the timing perturbation is chosen. For a nonzero perturbation, agreement at the first maximum forces $b=1$ almost surely. [Pages 7–10](overlap.pdf#page=7) derive this identity, give the separate law for a digit forgotten before computing the action and construct two factors with precisely the required intersection. The unconditioned version retains every clock outcome.

The choice of region matters. Comparing the **full** four-level action against a region without timing on this same observable rejects even the aligned law. Keeping the clock on both sides can admit both signs. [Page 11](overlap.pdf#page=11) gives the boundary cases.

## Why loops alone fail

On two independent fair binary addresses, exactly two of the sixteen sign laws satisfy every triangle comparison $b(x,y)b(y,z)=b(x,z)$. One is the constant $1$. The other is $xy$, with zero signed visibility. Restricting to a law depending only on the receiving position would force alignment. The existing replicated preparation leaves open both the third comparable link and the restriction to one endpoint.

| Pages | Result |
| --- | --- |
| [1–6](overlap.pdf) | The field response, regional modular actions, the complete-cell counterexample and the obstruction at full tensor cuts |
| [7–12](overlap.pdf#page=7) | Exact and approximate selection, order of restriction, two overlapping factors and dependence on the identification |
| [13–17](overlap.pdf#page=13) | A clock frequency, indistinguishable restricted states, direct visibility readout, sizes of fixed algebras and a symmetry of hidden digits |
| [18–19](overlap.pdf#page=18) | Existence of consistent axes around loops and the three-record comparison |
| [20–22](overlap.pdf#page=20) | Numerical results, lossless recovery and the missing geometric step |

These are results about the finite active arithmetic records. They do not derive a spacetime net, a universal interaction scale or a physical energy budget.

## Reproduce

Run in a writable copy of this directory with Python assertions enabled. The program regenerates the four tables. With `--plot` it also rebuilds [the vector figure](comparison.pdf).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check_overlap.py --plot > rerun.txt
cmp checks.txt rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode overlap.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode overlap.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The chart uses Liberation Sans with Vera as fallback. To redraw it separately run `python3 -B figures.py`. Last digits can depend on the platform.

| File | Contents |
| --- | --- |
| [routes.csv](routes.csv) | Four sign rules at $a=0.4$, thermal turn mean $4/7$. The gap and frequency are for clock levels 2 and 3. The distance compares the entire state diagonal on the signal label against the aligned one after removing hidden digits. |
| [visibility.csv](visibility.csv) | Resolved and reduced squared discrepancies at the first maximum of the resolved test, reduced initial speed and dimension of the largest fixed label algebra for 201 real means. |
| [calibration.csv](calibration.csv) | Dependence of the modular time, timing weight and whole-register witness denominator on the perturbation strength. |
| [triangles.csv](triangles.csv) | All laws on two fair signs. Columns mm, mp, pm and pp use minus and plus for each argument. The last column minimizes the mean squared residual over a choice of anchor. |
| [checks.txt](checks.txt) | Test log for the four-level path, restrictions, trace projections, fixed algebras and graph identities. |

The direct calculation exponentiates a 64-dimensional gated path before tracing out any records. The finite probe rotation reproduces the equilibrium mean needed for the timing check. A separate input tests the coherent response. The proof for the thermal modes is on [page 13](overlap.pdf#page=13).
