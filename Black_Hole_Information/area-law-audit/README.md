# Does Adelic ATG predict horizon entropy?

[Area-law audit](area-law-audit.pdf) · [Calculation](check_area.py) · [Results](checks.txt) · [Next study](../horizon-test/horizon.pdf)

This five-page study compares the existing spectral and information formulas with the leading Bekenstein–Hawking law. Matching a Schwarzschild slope after fitting an energy unit does not establish a physical area or determine Newton's constant. The Kerr comparison tests dependence on angular momentum at fixed mass.

## Reproduce

From this directory inside the repository, run the following with Python 3 and NumPy.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_area.py ../..
```

The script imports the earlier local studies, checks the finite examples and prints the entropy estimates. Compare with `checks.txt`. The asymptotic conclusions rely on the derivations in the PDF.

The manuscript source is [audit.py](audit.py). To regenerate the PDF and page previews, run `python3 -B audit.py` in a writable copy with ReportLab, Matplotlib, PyMuPDF and the DejaVu and Liberation TrueType fonts. The script uses the Linux font paths listed near its beginning.
