# Can fresh arithmetic records select speed one?

[Manuscript source](encounters.tex) · [Checks](check_encounters.py) · [Figure code](figures.py) · [Recorded run](checks.txt)

**Freshness alone leaves the answer open.** A local receiver compares probabilities of one arithmetic cell with and without a source pulse. In the normalized coordinate a signal at speed one means the difference stays bounded away from zero at distance $T$ after time $T$. The stronger test ahead of one asks for the difference to vanish uniformly at distances at least $(1+\varepsilon)T$ for every fixed $\varepsilon>0$.

A finite density of the original gates on finitely many moving paths still admits faster signals for suitable fixed finite-energy probes. When the encounters follow one speed and the flights between them grow long first, the same gate eventually erases the tested bit even at one. The exact dynamics of a prescribed oscillator contacting its own ray at fixed spacing remains open.

A different encounter uses the same reversible exchange as a control for comparing two currents. Only velocities shared by the two arms give a persistent local response. If one is the only shared velocity, the original test has limiting contrast greater than $1.74\times10^{-5}$ there. The model works at any positive fixed step spacing or Poisson rate. Its record is fresh in time and shared throughout each spatial layer. Independent point contacts would require a separate argument. The outer limit of possible influence still exceeds one.

## Reading map

| Pages | Question |
| --- | --- |
| 1–4 | Which arithmetic probabilities define the bit and its receiver? |
| 5–7 | How can finite-energy probes evade encounters on finitely many paths? |
| 8–13 | How does a persistent oscillator retain memory between long flights? Why do faint components decay slowly relative to their initial contrast? |
| 14–18 | How does one fresh triple control the two current fields? Why are correlated second moments needed to bound every fixed-size local detector? |
| 19–21 | Which velocities survive, how can one avoid resonances and what can a single clock do? |
| 22–26 | What do locality, ideal support, rate changes and leakage into uniform motion allow? |
| 27–30 | Which tests are numerical, which statements are proved under hypotheses, and what remains to be derived? |

The upstream studies are cited at revision `171863a` of `johnjanik/Adelic_ATG`. All speeds here refer to one oriented null direction with the common translation rate set to one. These calculations supply neither a physical choice of clock nor an expansion history for the universe.

## Reproduction

Run from this directory in a writable copy. The checker rewrites four CSV files. It uses Python and NumPy with assertions enabled. To regenerate the two vector figures, add ReportLab. The recorded environment used Python 3.12.14, NumPy 2.3.5 and ReportLab 4.4.9. The plotting script uses Liberation Sans when available at its Linux path, with ReportLab's Vera fonts as a fallback.

```sh
python3 -B check_encounters.py > rerun.txt
cmp rerun.txt checks.txt
python3 -B check_encounters.py --plot
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error encounters.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error encounters.tex
```

The supplied [contact figure](contact.pdf) and [comparison figure](comparison.pdf) suffice for the two pdfLaTeX runs without running Python. Use TeX Live with the packages named in the preamble, including the Palatino math fonts. The manuscript compiles as `encounters.pdf`. The second pass resolves internal destinations.

## Data and limits

* [contacts.csv](contacts.csv) has 364 tests at seven trial masses $q$. Each row gives the rounded contact count $n$, the product $nq$, the signed contrast divided by its free value and the small-mass law in equation (8). The loss diagnostic scales a geometric tail estimate plus the absolute input mass lost to truncation. The last column compares 20 and 24 returning occupation levels. The fresh occupation cutoff is 32 inclusive. Agreement to $10^{-8}$ in these rows is a numerical check. Floating-point rounding can affect the last digits.
* [shared.csv](shared.csv) gives the projected amplitudes within and between arms. Each arm of the toy model has weights 0.96, 0.02 and 0.02. The velocity excesses in toy units are zero and $\pm1$ on the first arm, zero and $\pm\beta$ on the second with $\beta=1$ or $1/2$.
* [histories.csv](histories.csv) records 100 complex matrix elements at two distinct momenta after removing the preserved component from the input. Layer counts run from $2^0$ to $2^{24}$. The two probabilities are the arithmetic swap probability and $1/2$ for comparison. A separate enumeration of all histories of lengths one through eight checks the full second moment in 32 cases. The toy spectrum supplies no decay rate for the infinite arithmetic spectrum.
* [controls.csv](controls.csv) compares the original receiver's limiting contrasts $\mathcal S(w/2)$, $\mathcal S(w)$ and zero for trial masses $0.95$ through $1$. These correspond to comparing the two arms, reflecting the relative motion and reflecting the active direction itself.

The script also uses rational bounds on shell weights, checks the two contrast lower bounds and traces the finite record gate explicitly. The limiting results depend on the analytic arguments in the manuscript. The next test is whether conservation under the marked arithmetic exchange protects a transported local current while still coupling every faster component to the records.
