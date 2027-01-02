"""All rational marks. Bound the simultaneous error in z and its angular derivative."""
import csv
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"Black_Hole_Information"/"direction"))
from arithmetic import coupling, V, Z, integral, primitive, SCALE, rounded

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

R = F(3, 2)
LAMBDA = coupling(R)
N = 256


def log(x, upper=True):
    return F(primitive(x, True)[int(upper)], SCALE)


def v3(n):
    k = 0
    while n % 3 == 0:
        n //= 3
        k += 1
    return k


def remainder(n):
    # max(1,|k|) <= 1 + sum_{i>=2} 1_{|k|>=i}. Count numerator
    # and denominator multiples, with zeta(3) < 5/4 for 3**i > n.
    m = 0
    while 3**(m+1) <= n:
        m += 1
    tail = F(2, 3*n*n) + F(m-1, n**3) + F(5, 4)*F(27, 26*27**(m+1))
    return 2*tail/(LAMBDA[0]*V[0]**3)


def main():
    c, d = log(R, False)**2, log(R)**2
    assert d < 1
    low = 2*(c-c**3/6)
    high = 2*(d-d**3/6+d**5/120)
    assert low > F('.3273') and high < F('.3274')
    print("amplitude bracket", float(low), float(high))
    print("pulse coefficient", *(float(x) for x in LAMBDA))
    # Lower and upper psi weights on C.  3.14159 < pi < 3.14160
    for n in (9, 4):
        print("psi mass, denominator", n,
              float(6*log(F(4, 3), False)/(n*Z[1]*F('3.14160')**2)),
              float(6*log(F(4, 3))/(n*Z[0]*F('3.14159')**2)))
    bound = F(0)
    with open("series.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["cutoff", "sum_hi", "tail_hi", "error_hi", "dominance_lo"])
        for a in range(2, N+1):
            for b in range(1, a):
                if gcd(a, b) != 1 or (a, b) == (3, 2):
                    continue
                q = F(a, b)
                # |sin(log(r) log(q))| <= log(r) log(q)
                k = max(1, abs(v3(a)-v3(b)))
                top = 2*k*coupling(q)[1]*log(R)*log(q)/LAMBDA[0]
                bound += rounded((0, top))[1]
            integral.cache_clear()
            if a in (32, 64, 128, 192, 224, 256):
                rest = remainder(a)
                vals = [bound, rest, bound+rest, low-bound-rest]
                w.writerow([a]+[format(float(x), ".14g") for x in vals])
    assert bound+rest < F(".242")
    assert (low-bound-rest)**2 - F(".075")**2 > F(".040")**2
    assert high+bound+rest < F(".57")
    print("finite sum, infinite tail and total error", *(float(x) for x in vals[:3]))


if __name__ == "__main__":
    main()
