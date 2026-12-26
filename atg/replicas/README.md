# Arithmetic measurements on replicas

Adelic ATG · Research note 34

[Read the note](atg-replicas.pdf) · [Open the experiments locally](replicas.html) · [LaTeX source](atg-replicas.tex) · [Calculator](replicas.py) · [Finite checks](check_replicas.py) · [Series](../README.md)

Do the replicated modular inclusions intrinsically require an independent choice between the original position and the arithmetic output in every trial?

**The answer depends on what is retained.** A shared swap is itself a state-preserving conditional expectation. It acts exactly like independent swaps on every individual pair. If the specified range is the algebra fixed by each separate exchange, uniqueness of the state-preserving conditional expectation forces the independent average. Recovering a sharp local setting through the individual conditional expectations also forces independent choices.

## One observable on two pairs

Give each pair a sign $h$ by comparing the two labels at the prime two, using the first binary digit at which they differ. The comparison reverses on exchange and has no ties almost surely. Put $H=h\otimes h$. Measure the overlap $\eta=\tau(H T_2(H))$.

| Rule | Effect on the product of signs | Overlap |
| --- | --- | ---: |
| Independent fair switches | Averages to zero | 0 |
| One fair switch per real depth class, with two equal classes | Survives precisely when the classes match | 1/2 |
| One shared fair switch | Always survives | 1 |

Pages 17–21 give the assumptions and proofs. With normal conditional expectations preserving both states, fixing the common invariant algebra, symmetric in the pairs, consistent on diagonal inputs at every size and equal to the fair average on a single pair, the two extreme overlaps determine the entire family. The middle line exhibits a genuine intermediate expectation. Once the depth information is forgotten, its reduced average loses idempotence.

## A fixed measurement recovers every mixed readout

Supply one batch of signals and another of reference inputs. Average the swap between each pair of corresponding records. Measure position on the first arm and the arithmetic output on the second. The resulting measurement recovers all mixed readouts by signed linear operations even when the choices are hidden. This is the minimal linear space closed under the paired test of page 9. One global permutation average can miss it.

In the seven-class example of [Note 33](../phase/atg-phase.pdf), two trials have rank 4,109 with a shared choice and 4,225 with paired exchanges. For the half-integral ball the two sign inputs give probabilities $5/8$ and $1/8$ after pairing with a normalized trace reference. Their phase information survives. Zero extra ATG cost for measured probability tables remains an additional requirement on the ambient implementation.

## Run the experiments

Open `replicas.html` in a browser. The four experiments work offline. From this directory, use Python 3.10 or later with the standard library.

```sh
python3 replicas.py settings 4 1/4
python3 replicas.py ranks 8 2
python3 replicas.py ranks 8 8 --binary
python3 replicas.py paired
python3 check_replicas.py
```

- `settings n error` shows how the setting words are distributed for a common threshold and a noisy local bit. The error probability ranges from 0 to 1/2.
- `ranks n block` groups the trials into consecutive blocks of at most the requested length and gives the exact rank and its logarithmic cost. Select `--binary` to retain only the ball measurement.
- `paired` evaluates the reference experiment for the two signs.
- The checks use the [matrix construction from Note 33](../phase/phase.py), exact row reduction, small exchange subgroups and finite depth classes. They verify examples and finite identities. The mathematical arguments have not been independently peer reviewed.

## Build the note

The [vector diagram](sources.pdf) is included. To redraw it, run `python3 sources.py` with ReportLab installed. Build with pdfLaTeX.

```sh
pdflatex -interaction=nonstopmode -halt-on-error atg-replicas.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-replicas.tex
```
