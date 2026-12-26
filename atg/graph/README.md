# Modular time and the full reversible graph

[Research note 29](atg-graph.pdf) · [LaTeX source](atg-graph.tex) · [Interactive examples](graph.html) · [Calculator](graph.py) · [Finite checks](check_graph.py)

**When does the arithmetic state force an operation to respect the prime decomposition of its random inputs?** For a single reversible isometry of the data and finitely many additive Haar seeds, extension to the algebra of simultaneous rational shifts is enough. Preserving the observed average and all its prime exchanges is weaker.

## Start with the fair sign at three

Use the parity of a seed to decide whether to negate the data at three. The average preserves the trace, the arithmetic state and the rational arrows. Its unit law splits across primes. Yet at input 1 modulo three its two outputs each have probability $1/2$, outside $\mathbb Z[1/3]$.

Keep the seed. The shift $8/7$ requires $7\Phi(8w)=8\Phi(7w)$ on complete records $w$. The left side erases parity before the sign is chosen. The right side remembers it. Even allowing a completely positive extension, this implementation retains at most half the squared trace norm of the shift. The bound is attained. For an arbitrary isometric implementation with $k$ seeds the upper bound is $1-3^{-(k+1)}$.

Open [graph.html](graph.html) locally and change the seed from odd to even. Then choose data 3 with an odd seed and compare one ternary digit with two.

## Main results

| Question | Result | Pages |
| --- | --- | --- |
| What do two copies of the observed average detect? | Preservation of the unordered finite observations is equivalent to prime independence for closed unit-group averages. | 3 |
| What do two copies of the complete input detect? | The unordered inclusion recognizes the prime sites. A reversible permutation preserving it factors across primes. | 4, 14 |
| When does a fixed transverse isometry extend to a state-preserving automorphism of the simultaneous-shift algebra? | Exactly when $\Phi(cx)=c\Phi(x)$ for all profinite scalars $c$. Each prime acts separately, the full graph comparison has a height-zero witness and every dilated distance is preserved. | 5–7 |
| What remains for completely positive extensions? | The optimal squared norm fraction equals the Haar measure of the set on which the two scaling orders agree. | 8–9 |
| Which arithmetic averages have such an isometric modular lift? | Exactly those fixing every first residue field, equivalently preserving every original Haar probability ring. | 10–13 |
| What if the precision, auxiliary algebra or role of the data changes? | Measurable seeds can give a fair sign even at three. Real depths can supply extra randomness. A faithful factor auxiliary in the full tensor-product model forces the identity. Pooling the raw fields of two runs also forces the identity. | 15–19 |

The lift realizes the **label law** of the arithmetic expectation. The synchronized algebra carries simultaneous shifts. It does not contain the entire moving data factor tensored with idle seeds. The full factor compression problem on page 17 is separate.

For an eligible nonidentity law, one seed suffices unless the group acts nontrivially modulo four, in which case two are necessary and sufficient. The identity needs none. These minima count additive Haar seeds for one fixed modular isometry. [Note 28](../dilation/README.md) gives a one-seed construction when only the graph comparison is required.

## Run the examples

Use Python 3.10 or later from this directory. The calculator and tests use the standard library.

```sh
python3 graph.py sign 3 1
python3 graph.py probe 6 2
python3 graph.py probe 30 10 --step 4
python3 graph.py lift 2 3 2 1 3 --group sign
python3 graph.py lift 2 4 2 1 --group deep
python3 graph.py lift 3 2 3 1
python3 check_graph.py
```

- `sign h k` computes agreement to $h$ ternary digits for the parity implementation and the upper bound on full retention for $k$ seeds.
- `probe m c` constructs a reduced rational $a/b$ with $a=c$ and $b=1$ modulo $m$. Increase `--step` to move the shift closer to one.
- `lift p digits y seed [seed]` evaluates the local homogeneous permutation. The default group is $1+p\mathbb Z_p$. Use `--group deep` for $1+p^2\mathbb Z_p$ or `--group sign` at two.

The checks cover the 720 permutations modulo six, the eight unit subgroups modulo fifteen, all 362,880 permutations of a pair of ternary digits under the pooling test, the obstruction modulo eight and finite reductions of the local constructions at two, three and five. They test finite consequences of the arguments. The general theorems have not been independently peer reviewed.

## Build the note

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-graph.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-graph.tex
```

The [vector figure](retention.pdf) is included. To redraw it, install ReportLab and run `python3 retention.py`.

Earlier arguments appear in [Adelic symmetry and tensor locality](../selection/README.md), [Modular sufficiency](../sufficiency/README.md), [Haar probabilities](../haar/README.md) and [Arithmetic dilation](../dilation/README.md).
