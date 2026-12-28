# Who retains the cost of a position phase?

[Research note 53](atg-phase-cost.pdf) · [Offline experiment](phase-cost.html) · [Calculator](phase_cost.py) · [Checks](check_phase_cost.py) · [All notes](../README.md)

Apply a binary position phase to four copies of the original arithmetic clock preparation. Measure how well the perturbed state can be distinguished from the initial one on the stationary algebra. The relative entropy of this pair is its **phase cost** in nats.

The reversible interaction with a shared readable pointer preserves the cost. Erasing the pointer can destroy the whole cost on a sector of positive measure. The example uses two devices with the same one-record channel, original reference laws and commuting expectations on the neutral replica graphs.

## One sign at full strength

Use the first half of the first depth shell. In each arm with depth $u$ set

$$
s(u)=1-2\mathbf{1}_{\{0\le u<\frac12\log 2\}},\qquad S=s^{\otimes 4}.
$$

Write $A$ for the joint stationary density and $B$ for its average over the pointer. The phase cost of $A$ is $D(SAS^*\Vert A)$. For the position-controlled interactions in the note, at any positive preparation strength, Theorem 5A proves

$$
D(SAS^*\Vert A)=D(SBS^*\Vert B)
\quad\Longleftrightarrow\quad A=\iota B,
$$

where $\iota$ includes ordinary data as a constant pointer section. The preparation gives an exact test. It does not force equality. The proof uses independence of the two record edges and almost sure finiteness of the four-arm rational orbits. The midpoint has exponential depth $\sqrt{2}$, so rational dilations cannot place it on an integer window boundary. This lets the sign vary with the allowed vertices fixed.

| Pages | Result |
| --- | --- |
| 2–6 | Construct the stationary pair and identify a two-vertex sector where the joint cost is positive and the reduced cost is zero. |
| 7–10 | For the entire first shell the leading loss scales as the eighth power of the one-arm strength. Compute the conditional crossing probabilities. |
| 11–15 | Test at any one positive strength with the midpoint sign, or at one explicit mixture with the full first shell. |
| 16–19 | Use the same finite sign table at two on all four arms. Bound the unresolved loss and recover the full mutual information by integrating over strengths. |
| 20–23 | Compute the rate when one hidden sign is shared with prepared trials left unchanged. |

## Run the experiment

Download [phase-cost.html](phase-cost.html) and open it locally. It has no external dependencies. **Depth cut** uses the four original copies with section integrals truncated at higher shell 80. **Phase cost**, **Weak input** and **Shared sign** illustrate normalized two-level blocks. The larger example amplitudes let the losses show up at ordinary plotting scales.

The calculator uses the Python standard library. Its shell command defaults to a cutoff of 320 and reports the analytic truncation bound separately from floating-point roundoff.

```sh
python3 phase_cost.py sector
python3 phase_cost.py shell --mark 2 --midpoint
python3 phase_cost.py shell --mark 101/100
python3 phase_cost.py edge --amplitude 1/16 --mean 0
python3 phase_cost.py weak --theta 1/2
python3 phase_cost.py residues --bits 12
python3 phase_cost.py trials --count 64 --changed 32 --amplitude 1/4
```

The sector command gives an explicit lower bound for the counterexample. At the original strength its conditional cost is about $6.04\times10^{-8}$ nats. The sector has weight about $8.47\times10^{-7}$, so this sector alone contributes about $5.11\times10^{-14}$ nats to the full gap.

The residue bound uses the coefficients of [Note 50](../sites/README.md). The original clock preparation is described in [Note 51](../forgetting/README.md). [Note 52](../clocks/README.md) explains the modular equality test.

For $n$ trials in the conditional binary example, let $m$ be the number changed and let $m/n$ tend to $f$. Put $C=2u\operatorname{arctanh}(u)$ for the cost per changed trial of amplitude $u$. The joint rate is $fC$. With one shared forgotten sign, the reduced rate is $C\min(f,1-f)$. Independently reset forgotten signs give zero reduced rate. An unchanged trial is a prepared copy carrying the same moving term. An input with no signal supplies no reference.

## Reproduce the note

Use Python 3.10 or later with NumPy for the checks, ReportLab for the optional figure rebuild, and pdfLaTeX for the paper. The figure is included.

```sh
python3 check_phase_cost.py
python3 rates.py
pdflatex -halt-on-error atg-phase-cost.tex
pdflatex -halt-on-error atg-phase-cost.tex
```

The finite checks count admissible residues, verify the orbit example, test the midpoint argument on finite lists, compare complex matrix entropies, check the polynomial sign averages, and enumerate both hypotheses through nine trials. The analytic arguments in the note address the limits. This is a research draft without independent peer review.
