# Measuring coherence loss at each prime

[Research note 46](atg-coherence.pdf) · [Offline experiment](coherence.html) · [Source](atg-coherence.tex) · [Python calculator](coherence.py) · [Finite checks](check_coherence.py)

**A fixed arithmetic preparation determines the loss at each prime in the measurement limit.** No external height budget is required. Finitely many local readings usually give a lower bound on loss. They can miss arbitrarily large additional loss.

## What is being measured?

Use the fixed input density of [Note 44, page 16](../compatibility/atg-compatibility.pdf) on each arm. Let $\ell_p$ be the relative phase distribution at prime $p$ for a fixed inversion-symmetric phase average. The retained fraction is $a_p=\ell_p(\{1\})$. Its complement $L_p=1-a_p$ measures coherence loss across **all powers** of that prime. Under the independent prime law of [Note 45](../amplitude/README.md), the continuous field amplitude is $a=\prod_p a_p$.

The probe reads the signed moment $m_k$ by comparing the mean of $(W_{p^k}+W_{p^k}^*)/2$ with its mean under ideal simultaneous averaging. The original calibration stays fixed. There are two equivalent ways to recover loss.

- **An experiment.** Form a chain of $n$ marked positions. Prepare the equal superposition and test its return after the operation. Page 5 constructs the matrix units from the compressed arrows in the measured corner.
- **A calculation from the fixed probe.** Measure the signed moments separately on fresh pairs and calculate the same return probability from

$$
B_{p,n}=\frac{n+2\sum_{k=1}^{n-1}(n-k)m_k}{n^2},
\qquad 1-B_{p,2^j}\uparrow L_p.
$$

The loss equals half the completely bounded distance from the ideal channel restricted to the stationary algebra at $p$. It is the supremum of the drops in probability over events that were certain at input. A single phase reversal can keep the squared norm of an individual arrow unchanged.

## What can finite observations establish?

The first $d$ signed moments give a Toeplitz matrix $M_{ij}=m_{i-j}$, with $0\le i,j\le d$. For $u$ the all-ones column, the sharp upper bound on $a_p$ is the largest $t$ with $M-tuu^*\ge0$. When $M$ is positive definite, mass zero at one is also possible. The singular case determines the law uniquely.

If a lower bound $A>0$ on **total** transmission has been established and primes are independent, the upper bounds $U_q$ on measured primes $q\in S$ also give

$$
 a_p\ \ge\ \frac{A}{\prod_{q\in S,\ q\ne p}U_q}.
$$

For $A=25/64$ and $m(2)=m(4)=m(3)=m(9)=5/8$, each measured prime transmits at least $25/48$ and every other prime at least $25/36$. This certifies a compatible extension to every replica count, even though the total amplitude in the example is below half. The finite return products approach the total **from above**. They cannot supply the premise $A\le a$ by themselves.

## How to distinguish preparations

| Pages | Finding |
| --- | --- |
| 4–8 | An angular tolerance yields a finite upper bound on large phase errors. Exact identity mass requires controlling phases arbitrarily close to one. |
| 9–12 | Compatible dyadic preparations can agree on an arbitrarily long list and have different losses. Even a known total product need not settle finite local bounds. |
| 13–14 | If $a>0$ and primes are independent, use the least prime $r_k>p^k$ to read ratios $r_k/p^k$ in $(1,2)$. This improves the reference signal. The change in the averaged reading is at most $4\log(1/a)/n$. |
| 15–16 | Every failure of compatibility across all replica counts has a finite witness. The first differing moment can occur beyond any specified order. |
| 17–19 | A phase law with positive dyadic coefficients at every power fails a 21-arm test. Three moments detect the obstruction. The note also gives a distance formula for compatible phase laws. |

## Reproduce the examples

Open [coherence.html](coherence.html) offline. In **Prime bounds** select **No calibration** and watch the lower transmission bound go to zero. In **Return test** increase the chain length until the readings diverge. In **Replica test** compare 20 and 21 arms at zero error. An inconclusive test gives no proof of extension.

Run with Python 3.10 or later. The calculator and checks use only the standard library.

~~~sh
python3 coherence.py local 5/8 5/8
python3 coherence.py local 1/2 1
python3 coherence.py certificate --order 2 --minimum 25/64
python3 coherence.py certificate --order 2 --minimum .38 --error .01
python3 coherence.py certificate --order 2 --minimum 0
python3 coherence.py pair --order 4 --slots 32
python3 coherence.py mark --prime 3 --exponent 4
python3 coherence.py witness --arms 21
python3 check_coherence.py
~~~

The local command accepts exact consecutive moments starting at the first power. It checks positive semidefiniteness and handles singular tables. For the two-prime example the certificate command uses the same error radius for all readings. The mark command uses trial division and is intended for small powers. Its signal ratio is a conservative bound from the actual Haar source.

The finite checks test the moment intervals, return probabilities, product bounds, marked ratios and triangle obstruction. They do not certify the limiting or operator-algebraic proofs. The note has not been independently peer reviewed.

To rebuild the PDF, use pdfLaTeX with Palatino and Helvetica. The included vector figure can be regenerated with ReportLab.

~~~sh
python3 curves.py
pdflatex -interaction=nonstopmode -halt-on-error atg-coherence.tex
pdflatex -interaction=nonstopmode -halt-on-error atg-coherence.tex
~~~
