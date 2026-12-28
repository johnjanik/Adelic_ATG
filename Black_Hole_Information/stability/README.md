# BHI-09 · Can the Dirac operator protect the pointer?

[Black_Hole_Information](../README.md) · [Previous study](../closure/README.md) · [Foundations](../../Foundations/README.md)

[Study](bhi-09.pdf) · [LaTeX](bhi-09.tex) · [Offline experiments](stability.html) · [Calculator](stability.py) · [Checks](check_stability.py) · [Spectral bounds](bounds.csv) · [Gates](gates.csv) · [Histories](histories.csv) · [Charge search](cuts.cpp) · [Memory search](synthesis.py)

**Question** · Does the calibrated self-dual Dirac geometry intrinsically require uniform pointer preservation? How robust is the entropy test under word errors, and how much control memory is needed for the next exact crossing swap?

**Computation** · These are the three investigations proposed on [page 28 of BHI-08](../closure/bhi-08.pdf#page=28). The first gives a negative answer in the measured representation and a constructive conditional result on the same ambient coordinates. The second identifies the precision of the word measurements needed for a uniform one-probe inference. The third separates the cost of visits from the cost of erasing the controller's information.

## 1 · What the Dirac operator can detect

**Computation** · The location of the pointer changes the result. Pages 2–8 use the same arithmetic window, trace, modular state and rotations at two throughout.

| Representation and requirement | Consequence for a matrix-valued position interaction |
| --- | --- |
| [Measured height operator](../../atg/measured/atg-measured.pdf#page=12) with the pointer on the coefficient leg, exact commutation and stabilized Fourier symmetry | A hidden residue sign still removes three quarters of the opposite-arrow signal in two independent uses. |
| Measured operator with the optional graph blocks, exact commutation | Each entry commutes with all the marked arrows and depth, hence is scalar on the pointer. |
| [Calibrated operator on the pointer coordinates](../../atg/diagonal/atg-diagonal.pdf#page=12), bounded commutator | A compactly supported perturbation using one odd residue modulo eight still leaks on the arrow $5/3$. |
| Same coordinates, uniform commutator bound and vanishing error on each fixed transported pointer arrow | The uniform pointer defect tends to zero, independently of the data matrix dimension. |
| Same coordinates, exact commutation of the multiplier | The multiplier is constant in the pointer coordinates. |

**Computation** · The finite test chooses primes $p>2^{j+1}$. When $p$ divides the pointer coordinate, a rational arrow $2^j a/p$ can carry it into the first real shell with high two-adic valuation. Unit rotations then move it by at most $1/(1+(j+2)\log 2)$. Equation (3) on [page 6](bhi-09.pdf#page=6) bounds the error by the measured arrow defects, that resolution cost and the probability of uncovered inputs. The finite list can be large. Page 8 shows why even $o(q^{-1/2})$ errors on each fixed arrow can miss the requested return precision.

## 2 · The tolerance for approximate positions

**Computation** · Let $q$ be the odd number of survivors. On weight $(q+1)/2$ use the repeated conditional density $\omega$, a unital trace-preserving permutation-covariant quantum channel $T$, and the mean probability $\eta$ of reading back an incorrect word. Let $e_q$ be the allowed upper bound on $\eta$. Uniformly over this class, vanishing total entropy loss on $\omega$ implies raw opposite-arrow deficit $o(1/q)$ exactly when, eventually, for some fixed $C$,

$$
 e_q\le \exp(-Aq+C\sqrt q),\qquad
 A=\frac{(1+\gamma)\log(1+\gamma)+(1-\gamma)\log(1-\gamma)}2
 =0.0066060257\ldots .
$$

**Computation** · The same statement holds after trace transpose recovery. For approximate covariance, [equation (8)](bhi-09.pdf#page=13) gives a sufficient condition. The entropy added by permutation averaging of the probe output must vanish for this argument. Trace distance $o(1/q)$ from its permutation average suffices. Optimal symmetry tolerance remains open.

**Computation** · The proof caps the input spectrum and extends the triple calculation to correlated states. The converse protects just the spectral degrees that contain most of the probe. At $q=8191$, the constructed channel changes each word with probability at most $3.923\times10^{-6}$ and has entropy loss about $7.627\times10^{-7}$ nats. Its arrow deficit exceeds $0.999993$ even after trace return. The mechanism requires a global spectral projection. Its availability at low arithmetic cost has not been established.

## 3 · Small controllers and overlapping blocks

**Computation** · A charge bit visits one site at a time in a fixed order. Each gate preserves total occupation and the memory returns to its initial value on the required inputs. The unsigned task complements the central weight and leaves the two neighboring weights fixed. The stronger version fixes all other weights too.

| Active sites | Fewest visits with unrestricted neutral memory | Least classical neutral states at this length, three weights | Least classical neutral states at this length, all words |
| --- | --- | --- | --- |
| 4 | 9 | 3 | 3 |
| 6 | 15 | 8 | 9 |

**Computation** · A current on a wire depends only on the observed input prefix and also only on the output suffix seen by the inverse. Enforcing both restrictions with charge conservation excludes every shorter schedule using only expectations. This covers coherent gates. At the minimum lengths, testing smaller neutral registers uses Boolean satisfiability for classical reversible permutations. The solver counts have no separate proof traces. The stored circuits give directly checkable upper bounds. Apply a phase on first visits to add the requested minus sign on the three-weight promise. The all-word tests refer to the unsigned action.

**Computation** · On balance, applying a clean crossing block to all sites except a selected pair and swapping that pair complements the entire word just when the pair differs. With only such smaller blocks and site permutations, $N/2$ smaller calls are necessary and sufficient for $N\equiv2\bmod4$, $N\ge6$. When $4\mid N$ this restricted composition fails. General linear schedules with live memory remain open.

## Reproduction

**Computation** · Run the following from this folder. Python 3.10 or later suffices for the calculator, and the checks require NumPy. The large numerical examples are compared with independent 48-digit incidence sums. The offline experiments use no server or remote libraries.

~~~
python3 stability.py --q 8191 --cut 3860
python3 stability.py --table
python3 stability.py --histories
OPENBLAS_NUM_THREADS=1 python3 -B check_stability.py
pdflatex -halt-on-error bhi-09.tex
pdflatex -halt-on-error bhi-09.tex
~~~

**Computation** · The optional exhaustive search uses a C++17 compiler and `python-sat`, tested with version `1.9.dev28`. The default solver is CaDiCaL 1.9.5. The three-weight exclusions were also checked with MiniSat 2.2 and Glucose 4.2. The all-word run with CaDiCaL can take several minutes. The search prints routes with zero-based indices. The published tables use one-based site numbers.

~~~
g++ -std=c++17 -O3 -Wall -Wextra cuts.cpp -o /tmp/bhi09-cuts
/tmp/bhi09-cuts 4 9
/tmp/bhi09-cuts 6 15
python3 -B synthesis.py /tmp/bhi09-cuts
python3 -B synthesis.py /tmp/bhi09-cuts --solver glucose42
python3 -B synthesis.py /tmp/bhi09-cuts --solver minisat22
python3 -B synthesis.py /tmp/bhi09-cuts --all-words
~~~

**Expectation** · These are mathematical results for specified logical sectors and interactions, pending independent review. A physical mechanism selecting these experiments or identifying a gravitational interior remains to be derived.

## Next computations in priority order

1. **Question** · What is the full arithmetic cost of the spectral counterexample? **Expectation** · Obtain an implementation or cost bound. Failure of cheap realization would leave more room for a stable test on physically accessible channels.
2. **Question** · Can one reduce the number and height of arrows in the finite pointer test? **Expectation** · Derive a resource estimate at the required precision. A negative result would separate finite verification from efficient access.
3. **Question** · Can carrying neutral information between smaller blocks escape the parity obstruction? **Expectation** · Test reusable controllers at eight sites. A negative result would constrain linear reconstruction protocols.
