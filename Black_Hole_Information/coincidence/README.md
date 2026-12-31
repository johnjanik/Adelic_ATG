# Can matter define separation?

[Study and proofs, 18 pages](coincidence.pdf) · [Previous question](../mutual/mutual.pdf#page=18) · [Gravity studies](../README.md)

**The present dynamics do not force physical separation to imply vanishing arithmetic overlap.** They do supply a way to define separation without a position operator. The distinction is testable on the actual arithmetic exchange.

## What can be established without a spatial chart?

Select a rational transition of the [three-arm interaction](../fronts/fronts.pdf#page=2) by the record on its other two arms. Between the two selected ports, the generator has an off-diagonal block proportional to the [weighted arithmetic shift](../../atg/marking/atg-marking.pdf#page=3). This gives a matrix element of the original generator. Evolving the compression separately would require more control.

On the continuous scalar profiles from either [height](../../atg/emergence/atg-emergence.pdf#page=5) or [heat](../../atg/marking/atg-marking.pdf#page=13) packets, let $\kappa_r=\log(r)/(2\pi)$ and $(V_a f)(k)=f(k-a)$. The [limiting block](coincidence.pdf#page=3) is $\gamma_r V_{\kappa_r}M_{\beta_r}$. Its gain $\beta_r$ is positive almost everywhere and has [exponential moments of all orders](coincidence.pdf#page=4). This holds for every fixed $r>1$ and every common subsequential limit.

For bounded square-integrable frequency profiles, the [amplitude under relative modular delay](coincidence.pdf#page=6) is entire. For two nonzero compact log smears, even one tagged transition cannot stay silent throughout a delay interval. Such a transition by itself makes no statement about spacelike signalling.

### A criterion using two labels

Use the steps $3/2$ and $4/3$ at a common modular origin. For each, compare the two ports through a bounded real nondecreasing function of the limiting exchange matrix. Assume its odd part yields positive gain almost everywhere. Write $C_r=V_{\kappa_r}M_{d_r}$ for the measured transfer block. [Pages 7–9](coincidence.pdf#page=7) and [page 15](coincidence.pdf#page=15) prove equivalence of the following.

1. Some nonzero pair $f,l$ has $\langle l,Wf\rangle=0$ for every finite product of the two blocks and their adjoints, including the empty product.
2. For both labels, $\|C_r f\|=\|C_r^* f\|$ on every input.
3. Each $d_r$ is a positive constant almost everywhere.

If a gain varies, the generated von Neumann algebra is all bounded operators on the scalar space. If both are constant, the normalized steps generate the multiplication algebra on the Fourier dual line. For any pair, writing $g,h$ for the corresponding log smears, separation under all products then means exactly

$$
S_r=\int_{\mathbb R} e^{-i\kappa_r z}\overline{h(z)}g(z)\,dz=0
\quad\text{for every }r\in\mathbb Q_{>0}
\quad\Longleftrightarrow\quad \overline h g=0\ \text{almost everywhere}.
$$

This recovers the [earlier comparison](../mutual/mutual.pdf#page=7). Its spectral coordinate has no automatic identification with physical position. The argument assumes access to composable comparisons on the same continuous scalar space. The [original discrete span](coincidence.pdf#page=10) has different spectral properties.

## What does the matter interaction do?

- **Linear transfer fails balance.** On the identity arrow in either port, the measured squared norms have ratio $r$. In the packet limit the positive decaying gain cannot be periodic as balance would require.
- **Spectral sign restores balance.** A [signed integral](coincidence.pdf#page=11) of sine responses recovers the polar shift strongly, with an explicit compact-band error estimate. The sign matrix element in the [finite two-bin test](coincidence.pdf#page=12) is zero while the scaled raw slope is $0.087476636$. A zero for one label does not certify separation.
- **Precision matters.** At $257/256$ the [direct rate](coincidence.pdf#page=13) is about $5.53\times10^{-14}$. A [sequence of 11,717 stronger steps](coincidence.pdf#page=14) approximates the frequency within $4\times10^{-7}$. Neither construction establishes bounded total ATG cost. [Arbitrarily small changes](coincidence.pdf#page=15) can destroy exact separation while changing each fixed finite product only slightly.

## Why physical separation remains open

[Page 16](coincidence.pdf#page=16) gives disjoint smears on $[0,1]$ and $[2,3]$ in a physical log coordinate. Applying the same admissible scalar phase $(\lambda-ik)/(\lambda+ik)$ to both assignments preserves the modular clock and is compatible with a [position-local mixer](../mutual/mutual.pdf#page=11). Yet $S_1=0$ and $S_r\ne0$ at **every** $r\ne1$. At $\lambda=1$ and $r=3/2$ the magnitude is $0.00225442703467$. This compares assignments for fixed physical inputs. Transporting the entire abstract experiment together preserves its probabilities.

[Page 17](coincidence.pdf#page=17) reduces the remaining premise. For real scalar identifications commuting with the modular clock, it would suffice for one coherent sum $c_1 C_{3/2}+c_2 C_{4/3}$ with both coefficients nonzero to have vanishing amplitude on **every** pair of disjoint smooth compact physical smears. Two simultaneous log shifts isolate the terms. Reality supplies the opposite directions. The assignments would agree up to signs and a common scale. That universal locality premise still needs a physical derivation. No physical radius or entropy bound follows yet.

## Reproduce

[Python checks](checks.py) · [Recorded output](checks.txt) · [PDF generator](study.py) · [Shared window integrals](../fronts/check_fronts.py)

| Data | Calculation |
| --- | --- |
| [Rates](rates.csv) · [Sequences](words.csv) | Rational enclosures of the source laws and balanced sequences of two shifts |
| [Shells](primes.csv) | Divisibility factors in the tail estimate |
| [Bins](bands.csv) · [Response](response.csv) | Finite-height compression, evolution and spectral sign |
| [Common phase](chart.csv) · [Stability](stability.csv) | Direct quadrature of the disjoint pair and a separate 17-site example |

Run from this directory. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8, PyMuPDF 1.26.6 and Linux Liberation and DejaVu fonts. Numerical diagnostics can differ in the last digits on other platforms. The finite examples check specific formulas. The infinite-dimensional conclusions use the proofs in the study.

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

The baseline for previous studies is c158481. The arithmetic label $r=1$ denotes zero modular frequency.
