# Contact or propagation?

[Study and proofs, 20 pages](causal-contact.pdf) · [Previous question](../coincidence/coincidence.pdf#page=17) · [Gravity studies](../README.md)

**A controlled response can identify a direct interaction and trace a reply through a specific record. Physical coincidence remains undetermined.** A reply can reach the sender's logical register at a new site. The same probabilities can then describe a comparison at one site or a sequence of operations connected by light rays.

## What can one measure on the original arithmetic arms?

For the [three-arm exchange](../fronts/fronts.pdf#page=2) $G$, let $R_i=-\log x_i$ and use the [interacting modular state](causal-contact.pdf#page=2) with log density $R_1+R_3+gG$ up to normalization. Keep this clock fixed between trials. The independent probes start with the arithmetic state on arms one and three and the trace on arm two, before local preparation. The product clock at $g=0$ cannot signal between arms. The choice $g=1$, the interventions and the readouts specify the experiment.

- **Direct coupling.** [Two senders](causal-contact.pdf#page=3) independently choose signs. The receiver compares its probability of a binary outcome for matching and opposite signs. The mixed difference has a nonzero linear term in modular duration, whichever arm receives. A pairwise interaction has zero linear term because each first commutator misses a sender or commutes with the effect. At $t=0.03$ the absolute contrast on each arm [exceeds](causal-contact.pdf#page=4) $10^{-7}$. Every pairwise comparison described there with the same probes and total interaction norm at most $0.027$ stays below $9.25\times10^{-8}$.
- **Detector dependence.** The [original position test](causal-contact.pdf#page=5) responds quadratically. In the finite arithmetic corner the interacting motion is [recurrent](causal-contact.pdf#page=6). For probe densities in $L^p$ with $p>1$, bounded effects have [entire responses](causal-contact.pdf#page=7). A nonzero difference cannot have a silent initial interval. This concerns the internal clock and supplies no physical travel speed.
- **A reply through one arm.** [Write a sign on arm one](causal-contact.pdf#page=8), evolve for $t$, replace arms one and three with fresh states independent of the sign, evolve for another $t$ and read arm one. Only the marginal on arm two survives the reset. The signed probability difference is approximately $-9.753\times10^{-10}t^2$ to leading order. At $t=0.002$ per leg its magnitude [provably exceeds](causal-contact.pdf#page=9) $1.3\times10^{-15}$. This is a theoretical witness with no claim of practical sensitivity. Randomly applying the phase $\exp(-i\pi R_2/\log(3/2))$ with probability one half at the reset and discarding the coin eliminates the reply exactly at every duration. It preserves all diagonal probabilities of the retained arm.

## When would the response certify a shared event?

[Suppose](causal-contact.pdf#page=10) writing and reading a given record at clock setting $s$ share a point $X_i(s)$ that varies right continuously. Suppose also that influence respects a closed antisymmetric causal order. If two records can influence each other at arbitrarily short positive delays, taking limits gives both $X_A(s)\preceq X_B(s)$ and $X_B(s)\preceq X_A(s)$. The points coincide.

The [null example](causal-contact.pdf#page=11) tests what happens without the point identification. In units with light speed one, take $u=T-X=e^s$ and $v=T+X=-b e^{-s}$. At $s=0$ a light signal from $b=4$ to $b=1$ travels for $3/2$ units of inertial time with zero change in $s$. A return to the original trajectory needs at least $\log 4$ in total modular delay. A [return to a register](causal-contact.pdf#page=12) can instead move forward through $4,2,1$, preserving the full labelled channel at every stage. The ambiguity applies to the stated accessible operations on one null stream. Access to a second physical coordinate or interventions at independently identified sites could distinguish the realizations.

## Can zeros of response reconstruct an order?

On the continuous scalar packet space, test a coherent sum of the $3/2$ and $4/3$ comparisons and its adjoint at [two common modular settings](causal-contact.pdf#page=14). Assume access to the whole family of input and output tests. Among the positive arithmetic gains of the study, a nontrivial real division blocking later inputs from earlier outputs in both directions exists exactly when both gains are constant. The [common divisions](causal-contact.pdf#page=15) are then measurable restrictions in the Fourier dual coordinate. Nesting under forward modular shifts selects [half-lines](causal-contact.pdf#page=16).

The spectral sign passes this test. The [original weighted transfer](causal-contact.pdf#page=17) fails. Small leakage [can hide a full mode](causal-contact.pdf#page=18), though there are [quantitative bounds](causal-contact.pdf#page=19) for regular probes. Identification with a spacetime region remains open.

**Next test** · Can the modular inclusions of writing and reading operations localize both in the same shrinking regions throughout the return experiment?

## Reproduce the results

[Calculations](checks.py) · [Expected output](checks.txt) · [Manuscript generator](study.py) · [Window integrals](../fronts/check_fronts.py)

| Data | What they check |
| --- | --- |
| [Direct](direct.csv) · [All receivers](receivers.csv) · [Position](position.csv) | Rational bounds for the original exchange |
| [Return](return.csv) · [Matrix return](return_matrix.csv) | Two-leg bound and independent finite graph control |
| [Matrix](matrix.csv) | Direct and pairwise responses, phases and conserved depth |
| [Null links](null.csv) | Time of flight and earliest physical return |
| [Leakage](leakage.csv) · [Odd paths](odd.csv) | Unstable cut and overlap estimates for regular probes |

Run from this directory with the adjacent fronts directory present. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8, PyMuPDF 1.26.6 and Linux Liberation and DejaVu fonts. The finite graph has its own weights. Floating point diagnostics can differ slightly across platforms.

~~~sh
set -eu
d=$(mktemp -d)
cp *.csv "$d"
OPENBLAS_NUM_THREADS=1 python3 -B checks.py > "$d/checks.txt"
for f in checks.txt *.csv
do
    cmp "$d/$f" "$f"
done
python3 -B study.py
~~~

The manuscript footer links use baseline 0fffedb. The accompanying archive contains the cited studies at the same relative paths for offline use.
