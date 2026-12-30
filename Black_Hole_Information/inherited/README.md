# What do the arithmetic inclusions determine?

[Read the 24-page study](inherited.pdf) · [LaTeX](inherited.tex) · [Checks](check_inherited.py) · [Previous study](https://github.com/johnjanik/Adelic_ATG/blob/202b40c647728a5df3049cacc8f1990c0decb4bd/Black_Hole_Information/overlap/README.md) · [Program](https://github.com/johnjanik/Adelic_ATG/blob/main/Black_Hole_Information/README.md)

**Finding** · The arithmetic operations can generate both objects before the interaction is chosen. The construction uses a replica of the entire signal-and-supply block and two identical timing bits. The original pulses and total modular clock leave the choice of physical regions open.

## How the construction works

* On two copies of a logical block, exchange the complete records. Averaging one marked flip under that exchange gives $B=(X_L+X_R)/2$. The full symmetric algebra also contains the swap and the projection onto $00$.
* For the two timing bits, the common modular flow of their first arms fixes exactly the clock algebra $\mathbb C\oplus M_2\oplus\mathbb C$. Its only off-diagonal pair connects $01$ and $10$. Equivalently, start with ordered positions and adjoin the center of the full replica fixed algebra. [Page 22](inherited.pdf#page=22) proves the identity.
* For a pair of regions with commuting reference expectations, omit both private addresses in the timed region and retain the unordered complete copies in the untimed region. This produces exactly the symmetric label intersection. The interaction can still depend on the hidden address. The restriction of the state averages it before the regional modular motion is computed.

The [original spare](inherited.pdf#page=7) uses opposite dilations of ratio $9/4$. Its first-arm frequency differs from the signal's by $\log(9/8)$. Their total modular frequencies both vanish. Identifying the two marked qubits is possible, but exchanging the original records does not implement that identification. A full replica consumes a second supply and has a smaller equilibrium activation probability.

## Conditional theorem

For the [four-stage interaction](inherited.pdf#page=14), use nonzero timing strength, full ordered clock positions, two independent probe turns with equilibrium means strictly between zero and one, and the arithmetic region family of [pages 11–13](inherited.pdf#page=11). The timed region may see any finite partition of the private addresses. Compare the two relative modular actions on their actual intersection.

**If the two actions agree there and the timed action moves any label observable, only the middle clock pair and the aligned exchange survive.** This holds with the probes present or after taking their equilibrium means. The phase may depend on both addresses and further hidden data. The [proof](inherited.pdf#page=20) uses the entire intersection. Testing $B$ alone would admit an extra endpoint coherence.

The diagonal clock passes for every phase. The isolated timing bits stay tracial through every original pulse. A test of the timing sectors would exclude the diagonal, with optimal equal-prior discrimination falling from $1$ to $5/6$ if the middle pair is lost. A requirement to preserve this conditional information has yet to be derived.

## Reproduce

Run from a writable copy of the study with Python assertions enabled. The script regenerates the six CSV files. Plotting regenerates both vector figures.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check_inherited.py --plot > rerun.txt
cmp checks.txt rerun.txt
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode inherited.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode inherited.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The plots use Liberation Sans with Vera as fallback. Last numerical digits may depend on the platform. Run `python3 -B figures.py` separately to redraw the [timing blocks](timing.pdf) and [frequency comparison](frequencies.pdf).

| Data | Interpretation |
| --- | --- |
| [addresses.csv](addresses.csv) | Intersections computed by projecting address-dependent label matrices. The last column is the operator norm of the commutator of the two reference projections. |
| [compatible.csv](compatible.csv) | All 257 agreements among 3,600 cases. Exactly 13 move labels, each using the aligned exchange and the middle clock cut. |
| [synchrony.csv](synchrony.csv) | Modular interval average of the desired entry for identical and mismatched first-arm clocks, with a sample unwanted frequency. |
| [speeds.csv](speeds.csv) | Maximum initial speed on three shared observables and the lower bound from equation (16) for seven phase laws and fifteen cuts after tracing out the probes. |
| [bounds.csv](bounds.csv) | Lower bounds on the speed for each retained link when the phase depends deterministically on a single fair sign. |
| [sectors.csv](sectors.csv) | Sector trace distance, equal-prior success and loss of relative entropy under each cut for five tilts. |
| [checks.txt](checks.txt) | Recorded checks of the matrices, projections, exact counts and inequalities. |

Each partition lists its cells separated by vertical bars. Clock indices 0, 1, 2, 3 mean $00,01,10,11$. Address indices use $(-,-),(-,+),(+,-),(+,+)$ in that order. The rule column gives the sign of the phase at those four addresses. A clock cell containing indices 1 and 2 retains that coherence. The numerical check builds the gated Hamiltonian separately in all four sectors of two reflection probes, then exponentiates it. The calculations concern finite arithmetic records and modular parameters. No physical energy calibration or spacetime cover is assumed.
