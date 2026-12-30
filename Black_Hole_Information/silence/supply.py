"""Supply an eight-position neutral pointer from independently read spare triples."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import csv

if not __debug__:
    raise SystemExit("Run without -O.")


def survival(n, p):
    return sum(comb(n, k)*p**k*(1-p)**(n-k) for k in range(n+1)
               if comb(n, k) < 8)


def mean(p):
    q = 1-p
    assert 0 < p < 1
    partial = sum(survival(n, p) for n in range(8))
    closed = 5+sum(p**n+q**n+n*(q*p**(n-1)+p*q**(n-1)) for n in (5, 6, 7))
    assert partial == closed
    for n in range(8, 25):
        assert survival(n, p) == p**n+q**n
    return partial+p**8/q+q**8/p


def main():
    mass_path = Path(__file__).resolve().parents[1]/"pairing"/"marks.csv"
    with mass_path.open(encoding="utf8") as inp, open("availability.csv", "w", newline="", encoding="utf8") as out:
        rows = csv.writer(out, lineterminator="\n")
        rows.writerow("q mean_active expected_raw_low expected_raw_high fixed_five_low fixed_five_high".split())
        for data in csv.DictReader(inp):
            q = F(data["ratio"])
            lo, hi = F(data["lower_mass_lo"]), F(data["lower_mass_hi"])
            p = q/(1+q)
            e = mean(p)
            # Outward rational rounding for positive means. Fixed-five figures
            # are numerical, computed at the two enclosed limits of the mass.
            raw_lo, raw_hi = e/(hi*(1+q)), e/(lo*(1+q))
            fixed = [(h*(1+q))**5*(1-survival(5, p)) for h in (lo, hi)]
            rows.writerow((q, str(e), raw_lo.numerator//raw_lo.denominator,
                           -(-raw_hi.numerator//raw_hi.denominator),
                           *[f"{float(z):.12g}" for z in fixed]))
            if q in [F(2), F(3, 2)]:
                print(q, "expected active", e, "expected raw",
                      f"{float(raw_lo):.7f}", f"{float(raw_hi):.7f}")

    with open("readout.csv", "w", newline="", encoding="utf8") as out:
        rows = csv.writer(out, lineterminator="\n")
        rows.writerow("x bits maximum_contrast error_equal_priors".split())
        for x in [F(1, 1000), F(1, 20), F(1, 5), F(1, 2)]:
            p = (1+x)/2
            for n in [1, 3, 5, 11, 51, 101, 501]:
                err = sum(comb(n, k)*p**k*(1-p)**(n-k) for k in range((n+1)//2))
                contrast = 1-2*err
                if n == 3:
                    assert contrast == (3*x-x**3)/2
                assert 0 < contrast < 1
                rows.writerow([float(x), n, f"{float(contrast):.12g}", f"{float(err):.12g}"])
    print("Availability tails and optimal odd pointer contrasts checked.")


if __name__ == "__main__":
    main()
