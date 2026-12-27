# Do independent records fix the tensor sites?

[Research note 50](atg-sites.pdf) · [Offline experiment](sites.html) · [LaTeX source](atg-sites.tex) · [Python calculator](sites.py) · [Finite checks](check_sites.py)

**The independent data have a canonical tensor decomposition. Sharing a readable pointer gives conditional independence over its position algebra.** The reduced operation can still correlate the two data sites.

At precision $k$ the ring $(\mathbb Z/p^k\mathbb Z)^2$ has two primitive idempotents. They distinguish the two scalar slots at a single prime. On the complete data records one can exchange the first record between independent trials while keeping the second fixed. If both laboratories also have access to the same pointer, that exchange cannot move the common event for one laboratory and fix it for the other.

## Two repetitions

Use the eight classes at two from [Note 49](../cancellation/README.md). The sign is negative just when a record's class matches a uniform pointer word. For opposite steps the matrix is

$$
G=\tfrac12 I_8+\tfrac12\mathbf 1\mathbf 1^\top.
$$

Each diagonal entry is one. Every other entry is one half. When the two pairs use independent words, exchanging the first records changes the product on classes $(0,0),(1,1)$ from $1$ to $1/4$. When one word controls all four records, the exchange simply reorders four scalar factors. The product stays one. Both experiments have the same two-record marginal.

In the [offline experiment](sites.html), switch the first tab between independent draws and a single draw. In **Include idle steps**, the common-sign device has the same one-record channel as the eight-class device. It passes the balanced test and fails once one record may move alone.

## Count the shared input

A finite readable pointer with law $\pi$ supplies a diagonal tensor $\Delta_\pi=\sum_t\pi_t e_t\otimes e_t$ when both sites may read it. It has rank equal to the number of occupied words. Each site applies its own controlled signs. This is an explicit arithmetic restriction even at separate sites.

| Eight-class comparison | Extra bits per trial |
| --- | ---: |
| Product data alone | 3 |
| Supply one common word per trial | 0 |
| Supply and keep that word, allowing correlation | 0 |
| Supply and return it independent of the answer | 3 |

A bit here measures the logarithm of the number of extra direct copies. For fixed nonzero rational matrices of ranks $r$ (target) and $s$ (supply), the optimal rate is $\max(0,\log_2(r/s))$. The proof includes both ATG errors. A single diffuse pointer can supply fresh words from disjoint digits. Reusing the same word over a batch has a different effect.

## A test on the arithmetic state

At a given prime take two identical independent perturbations in the marked direction and average over their common modular clock. The relative entropy lost when the pointer is forgotten equals the mutual information between its classical label and the stationary output. At constant nonzero one-step mean the following are equivalent.

- Independent repetitions pass the partial exchange on the balanced input.
- The Gram kernel has rank one.
- The stationary probe loses zero relative entropy.
- The phases cancel on opposite steps.

At mean zero a deterministic relative sign can survive. Pages 15–16 give one probe for all rational marks and recover the smallest classical record sufficient for the conditional stationary actions. Page 17 shows why a small positive loss cannot replace exact equality in arithmetic comparison.

These tests use the readable position algebra of [Note 48](../pointer/README.md). The choice of unassisted comparison or independent return remains additional. The note does not assume that consistency on stationary data extends to every moving pointer observable.

## Reproduce the calculations

Run with Python 3.10 or later from this directory. The calculator and checks use the standard library.

~~~sh
python3 sites.py exchange 0 0 1 1
python3 sites.py exchange 0 0 1 1 --one
python3 sites.py cost 4 1
python3 sites.py cost 4 4 --return-word
python3 sites.py table words --matrix
python3 sites.py table common
python3 sites.py table twist
python3 sites.py entropy --bits 3 --active 1/1024 --delta 1/4
python3 check_sites.py
~~~

Open the HTML locally. The [diagram](exchange.pdf) is included. Regenerate it with [exchange.py](exchange.py) and ReportLab if needed. The manuscript builds with pdfLaTeX.

~~~sh
python3 exchange.py
pdflatex -interaction=nonstopmode -halt-on-error atg-sites.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-sites.tex
~~~

The checks enumerate finite exchanges and sign tables, compute exact ranks, compare eigenvalue formulas and check the two-level entropy bounds. They do not verify the general proofs. The research note has not been independently peer reviewed.
