# Arithmetic precision for auxiliary systems

[Research note 30](atg-filtration.pdf) · [LaTeX source](atg-filtration.tex) · [Interactive experiments](filtration.html) · [Calculator](filtration.py) · [Checks](check_filtration.py)

**What forces an auxiliary system to use the original finite-precision filtration?** A quotient of genuine additive adelic replicas inherits it automatically. The trace, arithmetic state and unfiltered exchanges of complete records allow more freedom. A reversible operation needs a compatibility condition with the additive geometry.

## A single test on complete records

Take two independent inputs, including their Haar seeds. Keep the real depths fixed and add the same label vector to both inputs. Ask whether the transverse distance between the two **outputs** changes.

For a state-preserving automorphism of the simultaneous rational shift algebra, invariance under these common translations implies exact equality of input and output distances. Even a measurable implementation then comes from one fixed, depth-independent isometry. The test prescribes no permutation of finite labels and no numerical output distance.

The proof uses the shift $(b+1)/b$. Its initial support is the set of labels divisible by $b$ at depths above $\log(1+1/b)$ in each field. Modular time fixes these supports. For multiples $b$ of $m$ the depth boxes exhaust the first shell, and translations carry the information at zero to every residue class modulo $m$.

For the closed unit-group laws of [Note 29](../graph/README.md), this recovers prime independence, preservation of $\mathbb Z[1/m]$ at every modulus, the full graph comparison and vanishing dilation slopes.

## Results by model

| Model | What is determined | Pages |
| --- | --- | --- |
| Compact additive Haar auxiliary with injective integer maps and $k$ real coordinates in the trace-preserving shifts | The quotient at $m$ is isomorphic to $(\mathbb Z/m\mathbb Z)^k$. The intersection of the kernels is exactly the connected component of zero. | 2–4 |
| Translation-invariant observation of genuine replicas | Its quotient levels are exactly the intersections with the original levels. | 5 |
| Two copies with the simultaneous affine action | The invariant algebra recognizes each equal-size congruence partition without choosing coordinates. | 6 |
| Modular operation with the common translation symmetry of the output distance | Every residue level and the complete transverse metric are preserved. | 7–10 |
| Trace, state, original data observables and unfiltered exchanges alone | Small changes of the seed unit digits rule out any invariant exhaustive family of finite diagonal levels. | 11–12 |
| Relative entropy and finite errors | A single relative entropy equality is equivalent to the symmetry. Quantitative bounds control each fixed level. | 13–16 |
| Conditional expectation retaining separate rational shifts in every replica | The expectation commutes with residue averaging. It can merge labels into orbits. Simultaneous shifts alone do not suffice. | 17–18 |

## Try the fair sign at three

Open [filtration.html](filtration.html) locally. The first example compares $(1,3)$ and $(1,6)$. The sign rule negates both fields when their leading nonzero ternary digits differ. Their output residues disagree modulo three. Adding one to each seed makes the outputs agree while leaving the input difference unchanged. For independent Haar records and a common Haar translation, this verdict changes with probability $788/9477$.

The second panel shows how translated modular sources cover a residue class. The third distinguishes the Haar mass of an orbit from the conditional probability of one of its labels.

## Reproduction

Use Python 3.10 or later from this directory. The calculator and checks use only the standard library.

```sh
python3 filtration.py source 3 6 1
python3 filtration.py source 3 24 1
python3 filtration.py sign 1 3 1 6 0 1
python3 filtration.py defect
python3 filtration.py bound 3 2 0.000001
python3 check_filtration.py
```

- `source m b h` gives the depth threshold and translates for the class of $h$ modulo $m$ at the finer modulus $b$.
- `sign y z u v h k` compares two data-seed pairs before and after adding $(h,k)$.
- `defect` computes the exact three-adic change probability by rational moments.
- `bound m s delta` minimizes the error bound (10) over the first 500 multiples of $m$. Use `--steps` to change the range.

The checks include 2,520 balanced partitions, two finite depth boxes, additive quotients, refinements of sign orbits and a separate ternary count through eight digits. They check finite consequences of the proofs. The general arguments have not been independently peer reviewed.

Build the note with pdfLaTeX. The [vector illustration](sources.pdf) is included. To redraw it, install ReportLab and run `python3 sources.py`.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-filtration.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-filtration.tex
```

Background on the measured model is in [Note 20](../measured/README.md), [Note 23](../selection/README.md) and [Note 24](../sufficiency/README.md). [Notes 27](../haar/README.md), [28](../dilation/README.md) and [29](../graph/README.md) develop the arithmetic sampling and full graph tests.
