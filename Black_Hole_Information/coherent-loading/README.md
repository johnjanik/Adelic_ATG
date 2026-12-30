# Can the pulse load its own clock?

[Research note](coherent-loading.pdf) · [LaTeX](coherent-loading.tex) · [Previous question](../autonomous-clock/autonomous-clock.pdf#page=22) · [Pulse definition](../generation/generation.pdf#page=2) · [Arithmetic window](../../atg/modular/atg-modular.pdf#page=5)

**The original independent pulse cannot perform the coherent load.** There is an exact circuit using joint control of the marked arithmetic arrows. It preserves reference entanglement, gives every partner the same complex amplitude and returns the auxiliary record to its free evolution. A separate calibration test excludes the proposed doubling resonance for every strength of the original pulse. A different rational mark works at a tuned strength.

## What is actually derived?

The comparison gives a uniform line in each four-port list, with projector $\Pi$ on their sum and angular frequency $\Omega=\log((1+3x)/(1-x))$. Here $x=|z|^2/(ad)$ uses the original full first doubling edge. This is the [group recovered by order comparison](coherent-loading.pdf#page=3). The [previous commutation criterion](../autonomous-clock/autonomous-clock.pdf#page=4) still governs whether the full relative cocycle equals this group.

| Test | Result |
| --- | --- |
| [Coherent reversal on all 80 inputs](coherent-loading.pdf#page=7) | A neutral reflection followed by controlled flips maps the physical one-upper pointer into one heavy and three light positions. The inverse cancels the local phases. At the half-turn the ready amplitude is $+1/2$ and every partner amplitude is $-1/2$. Resampling addresses before the dressed inverse reduces the squared fidelity to about 0.791 in the specified experiment. |
| [Independent local pulses](coherent-loading.pdf#page=9) | A ready load is entangled across the partner sites. Even independent filters followed by one projection onto the literal code have at least $3/5$ relative success-probability defect for one accepted amplitude with the required bright row. |
| [Modular-covariant processing](coherent-loading.pdf#page=11) | For a stationary ready input, $n$ fresh pulse states and an invariant success event, the conditional infidelity is at least $1/(1+3\exp(0.02922 n\lvert s\rvert))$. Even a joint device in this class cannot prepare the exact pure load at finite strength. |
| [Unrestricted auxiliary input](coherent-loading.pdf#page=12) | A faithful auxiliary on an uncut tensor product would force a vanishing complex moment of the clock density. Finite products of the original windows fail this test for the continuous doubling clock. |
| [Global bound](coherent-loading.pdf#page=17) | Going above two needs extra square divisibility and going below one needs a shared divisor. The all-strength bound $x<0.116752$ implies $\Omega<0.613\log 2$. Doubling would require $x=1/5$. |
| [Reachable alternative](coherent-loading.pdf#page=20) | A finite orbit calculation with directed tail bounds gives $x(3290)>0.0125$. Continuity gives some $6<s_*<3290$ with $x(s_*)=1/81$ and gap $\log(21/20)$. The crossing is an existence result. No value or uniqueness of $s_*$ is claimed. |
| [Physical implementation](coherent-loading.pdf#page=24) | A single extra triple conditioned on its lower $21/20$ level works on all pointer addresses. With an unknown initial level the half-turn remains exact and intermediate times can reverse. A [common subwindow](coherent-loading.pdf#page=26) avoids the extra triple at a small conditional mass of about $2.06\times10^{-34}$ for the six pointer addresses. |

A [second symmetric coupling](coherent-loading.pdf#page=27) has the same clean reversal and a different transition probability. Neither the calibrated strength nor the controlled use of a frequency component follows from the independent preparation. Access to an operator defined by spectral calculus does not itself give a finite-time protocol to isolate it.

## Reproduce the calculations

Run from this directory with Python assertions enabled. Keep [blocks.py](../pointer-algebra/blocks.py), [arithmetic.py](../direction/arithmetic.py) and [bounds.py](../generation/bounds.py) in the indicated sibling folders. All inputs are generated locally.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in pulse calibration copies orbit strong intersection loader echo obstructions
do
    python3 -B "$f.py" > "$f.log"
    cmp "$f.log" "$f.txt"
done
python3 -B figures.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode coherent-loading.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode coherent-loading.tex
~~~

The reference run used Python 3.12, NumPy 2.3.5, ReportLab 4.4.9 and pdfLaTeX with Palatino, Helvetica, Courier and microtype. The figures use Liberation Sans with Vera as fallback. Last digits of floating-point checks may vary. Bit zero is on the right of binary strings. Regenerate the orbit table before the figures.

| Program | Evidence |
| --- | --- |
| [pulse.py](pulse.py) and [calibration.py](calibration.py) | Directed rational [pulse envelopes](pulse.csv), [coefficient bounds](pulse.txt), [slope and weak resonance](calibration.txt). |
| [copies.py](copies.py) | [Derivative and conditional copy bounds](copies.txt) with a rational exponential remainder. |
| [orbit.py](orbit.py) | [Global upper bounds](orbit.csv) and [log](orbit.txt). The finite rows use a union bound and separately controlled high numerator and denominator events. |
| [strong.py](strong.py) | [Positive crossing certificate](strong.txt). Four integer Taylor calculations, directed probabilities, omitted orbit tails and phase error. The full census runs through height 84. |
| [intersection.py](intersection.py) | [Directed masses](intersection.txt) for both rational marks, disjoint ranges and conditional six-address fractions. |
| [register.py](register.py) and [loader.py](loader.py) | [All 80 substitutions](permutation.csv), [motion checks](motion.csv) and [log](loader.txt). Integer identities and seeded numerical tests on a reference-entangled input. |
| [echo.py](echo.py) | [Numerical address moments](echo.txt) at two depths and [mixed flag tests](flag.csv) on 17 angles. |
| [obstructions.py](obstructions.py) | [Sharp filter example, complex moment and alternate reflection](obstructions.txt). The analytic inequalities are proved in the note. |
| [figures.py](figures.py) | [Cycle](route.pdf), [physical labels](labels.pdf), [coherence bounds](gap.pdf), [flag error](flags.pdf). |

**Next question** · Can a local interaction between replicas generate the controlled $21/20$ flip and its inverse, including the initial source restriction, while preserving a superposition of the bright and dark directions at the quarter-turn?
