# A Bekenstein bound on the arithmetic null line

[Eight-page study](null-bound.pdf) · [Original spectral comparison](../../atg/bekenstein/atg-bekenstein.pdf) · [Research index](../README.md)

**The existing continuous fluctuation representation gives a local information bound.** Write $R=(b-a)/2$ for half a null interval and $E_+$ for the expectation of its positive translation generator. For a finite ensemble of regular localized signal vectors, an observer measuring the interval can recover at most

$$
I(X;Y)\ \le\ \frac{2\pi}{\ln 2}\,R\,\overline E_+
$$

bits. Each signal must agree with the vacuum on both exterior half-lines. [Page 2](null-bound.pdf#page=2) states the domain assumptions and the correction for exterior relative entropy. The proof uses the [two-cut identity](../trace-test/trace-test.pdf#page=11) twice, with one common interval receiver. It applies in the [selected line representation](../../atg/emergence/atg-emergence.pdf#page=12). The recurrent modular clock on the finite corner alone does not give such a line.

For coherent signals restricted to the interval current algebra the [exact modular weight](null-bound.pdf#page=4) gives the smaller ceiling $\pi R\overline E_+/\ln 2$. At unit energy on $(0,1)$ the [earlier sine pulse](../modular-response/modular-response.pdf#page=3) has interval relative entropy $\pi/3+133/(144\pi)$ nats. A polynomial pulse has $\pi/3$ nats, recovered independently by the [limit of a primitive rational sum](null-bound.pdf#page=6). These numbers measure distinction from vacuum. Actual label information depends on the ensemble and receiver.

## Physical scope

The ordinary Bekenstein bound uses the circumscribing spatial radius, total physical energy and thermodynamic entropy. Showing that a physical system has the required encoding and energy-radius comparison remains open. A fitted comparison with the [Schwarzschild entropy](../area-law-audit/area-law-audit.pdf) cannot provide this identification. If the maximal one-flip alphabet is locally readable with vanishing error at energy bounded by a fixed multiple of the reference spectrum, its [required null radius](null-bound.pdf#page=8) grows at least as the square root of the arithmetic level.

For the physical and mathematical background see [Bekenstein (1981)](https://doi.org/10.1103/PhysRevD.23.287), [Casini](https://arxiv.org/abs/0804.2182), [Longo and Xu](https://arxiv.org/abs/1802.07184) and [Morinelli, Tanimoto and Wegener](https://arxiv.org/abs/2107.00039).

## Reproduce

The [checks](check_bound.py) require NumPy and SciPy. The [document generator](study.py) uses ReportLab, Matplotlib, PyMuPDF and Liberation and DejaVu fonts under the Linux system font directory. The reference versions are Python 3.12, NumPy 2.3.5, SciPy 1.17.0, ReportLab 4.4.9, Matplotlib 3.10.8 and PyMuPDF 1.26.6. Work from this directory.

~~~sh
set -eu
d=$(mktemp -d)
cp arrows.csv "$d/reference.csv"
OPENBLAS_NUM_THREADS=1 python3 -B check_bound.py > "$d/results.txt"
cmp results.txt "$d/results.txt"
cmp arrows.csv "$d/reference.csv"
python3 -B study.py
~~~

The [log](results.txt) records the two pulses, offset and asymmetric checks, the Mellin integral, the Schwarzschild benchmark and the largest finite row. The [table](arrows.csv) contains all powers of two through 4096. Finite rows are floating-point sums of the leading replica coefficient. Last digits may vary with the numerical libraries. The limit and inequalities follow analytically in the study.
