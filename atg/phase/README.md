# Tensor comparison and phase independence

Adelic ATG · Research note 33

[Read the note](atg-phase.pdf) · [Open the experiments locally](phase.html) · [LaTeX source](atg-phase.tex) · [Calculator](phase.py) · [Finite checks](check_phase.py) · [Series](../README.md)

Does the original ATG asymptotic comparison force the averaged arithmetic outputs of a Fourier implementation to depend only on the input position probabilities?

**No.** A local dyadic operation on one auxiliary coordinate at the prime two passes the comparison in both directions. It fixes every wavefunction on the integral strip and commutes with the additive Fourier transform. Two inputs with equal position probabilities give opposite answers to the same arithmetic measurement after averaging.

## The four occupied cells

Use the 64-cell grid $2^{-3}\mathbb Z_2/2^3\mathbb Z_2$. Each entry below is an amplitude before division by two. The window is the first shell scaled by $1/2$, with the other fields chosen as on page 8.

| Trial | Cell 4 | Cell 36 | Cell 60 | Cell 28 | Probability inside before | Probability inside after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Even | +1 | −1 | +1 | −1 | 1 | 1 |
| Odd | +1 | −1 | −1 | +1 | 1 | 0 |

The operation swaps two odd subspaces and fixes their orthogonal complement. On this grid its $n$th tensor power acts on one specified site with entry height $4n$ bits. It uses one copy and both approximation errors vanish. Each fixed refinement has a linear height bound as well. The comparison does not prescribe a common height constant across all refinements.

The amplitude columns already distinguish the two trials. Their input position probabilities coincide. Across the cut between the trial and the arithmetic answer, the probability table has rank one before the operation and rank two afterwards. The optimal additional cost for this measured table is one bit per copy, allowing both errors. This excludes an implication for a fixed ambient implementation. The same shell action also has the identity implementation.

## What would suffice?

On each grid, take a single uniform input and change the phases of at most two cells at once. For each invariant event compare the resulting probability columns with repetitions of the unchanged column. Zero extra ATG cost for all these tables at sufficiently fine precision is equivalent to phase independence. Pages 11–13 prove the criterion on the ambient adelic space. Under the assumptions of [Note 32](../windows/atg-windows.pdf) it recovers all rational windows.

On pages 15–16 a different experiment keeps both the original position readout and the output valuation. A choice for the entire batch has zero asymptotic overhead. Independent choices for every replica cost $\log_2(65/64)$ bits per copy for the 64-cell example.

## Run the experiments

Open `phase.html` in a browser. It works offline. Run the following commands from this directory with Python 3.10 or later. The calculator and checks use the standard library.

```sh
python3 phase.py packet 3 0
python3 phase.py packet 3 180
python3 phase.py grid 3 3
python3 phase.py readout 3 10 6
python3 phase.py rates 3 3 8
python3 check_phase.py
```

- `packet b angle` takes the outer sphere index and the relative angle in degrees. It reports the probability and the integral of the squared averaged density at two for two fields.
- `grid b k` constructs the sparse integer numerator of the matrix at grid level $k$. Use odd $b\ge 3$ and $b\le k\le 6$ for explicit matrices.
- `readout b k bits` gives the extrema over all phases for a uniform input and rounds them down to the requested binary precision.
- `rates b k n` gives the exact ranks for $n$ copies of the position and valuation experiment. These last two commands use formulas.

The checks compare the matrix with a construction from subgroup averages and check its square, refinement, dyadic height, probability laws and an orthogonal dyadic change of basis. Fourier commutation is checked exactly at levels 3 and 4 using the cyclotomic polynomial for a power of two. Further tests cover phase reconstruction and measurement ranks. The proofs of the general statements in the manuscript have not been independently peer reviewed.

## Build the manuscript

The [vector figure](sources.pdf) is included. To redraw it, run `python3 sources.py` with ReportLab installed. Then build with pdfLaTeX.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-phase.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-phase.tex
```
