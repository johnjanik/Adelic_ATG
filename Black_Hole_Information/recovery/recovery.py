"""Finite calculations for BHI-03. Only the Python standard library is needed."""
from __future__ import annotations

import argparse
import csv
import sys
from fractions import Fraction
from math import asin, comb, gcd, log2, sqrt
from typing import NamedTuple


class Affine(NamedTuple):
    words: int
    orbits: int
    fixed: int
    plus: int
    minus: int


def affine(n: int) -> Affine:
    """Weight n/2 and zero binary sum, then affine-line orbits."""
    if n < 8 or n & (n-1):
        raise ValueError("take n a power of two at least 8")
    m = n//2
    translations = (n-1)*comb(m,m//2)
    words = (comb(n,m)+translations)//n
    orbits = (words+translations)//(n*(n-1))
    fixed = 2**(m-1)//n
    return Affine(words, orbits, fixed, (orbits+fixed)//2, (orbits-fixed)//2)


def multiplicities(n: int) -> tuple[int,int,int]:
    if n < 4 or n%2:
        raise ValueError("use an even number of records at least four")
    a, b = comb(n-2,n//2), comb(n-2,n//2-1)//2
    return a,b,b


def rate_limit(e: float) -> float:
    """Bound on log2(k)/(n-1) for the entire sign code."""
    if not 0 <= e <= 1:
        raise ValueError("error must be in [0,1]")
    if e == 0:
        return 0.0
    p = min(e*e,0.5)
    return -p*log2(p)-(1-p)*log2(1-p)


def near_full(r: int, length: int, q: int) -> tuple[int,int,float,float]:
    """Records used, generator group length, discard bound and error bound.

    Uses 2^n / binom(n,n/2) <= sqrt(2n) and the sum of at most
    four deletion angles. These bounds can be loose for small graphs.
    """
    if r < 5 or r%4 != 1 or length < 1 or q < 1 or r//(2*q) < 5:
        raise ValueError("need r=1 mod 4, positive length, and r >= 10q >= 10")
    n = r*(r-1)*length
    b = r//(2*q)
    outside = min(1.0,comb(r,2)*2.0**(-length)*sqrt(2*n))
    # arcsin(sqrt(x)) is subadditive for nonnegative x,y with x+y<=1.
    error = min(2.0,4*asin(1/sqrt(b)))
    return n,b,outside,error


def edge_signs(n: int, edges, bits: int) -> int:
    """Return an n-bit mask of the negative local phases."""
    mask = 0
    for a,(i,j) in enumerate(edges):
        if not 0 <= i < j < n:
            raise ValueError("each edge must have 0 <= i < j < n")
        if bits >> a & 1:
            mask ^= (1<<i) | (1<<j)
    return mask


def phase_test(n: int, coherence: Fraction) -> tuple[Fraction,Fraction,Fraction]:
    """Product input with arithmetic population and a common local phase."""
    if n < 2 or n%2 or not 0 <= coherence <= 1:
        raise ValueError("use even n>=2, coherence in [0,1]")
    bias = coherence**n
    shell = comb(n,n//2)*Fraction(2,9)**(n//2)
    return shell, bias, (1-bias)/2


def affine_rows():
    yield ["records","allowed_words","orbits","fixed_orbits","positive",
           "negative","positive_bits_per_record","retained_sign_fraction"]
    for a in range(3,11):
        n = 2**a
        counts = affine(n)
        yield [n,*counts,f"{log2(counts.plus)/n:.10f}",
               f"{2*counts.plus/comb(n,n//2):.10e}"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table",action="store_true",help="rebuild affine.csv")
    ap.add_argument("--records",type=int,default=32)
    ap.add_argument("--coherence",type=Fraction,default=Fraction(99,100))
    args = ap.parse_args()
    if args.table:
        csv.writer(sys.stdout,lineterminator="\n").writerows(affine_rows())
        return
    n = args.records
    if not 4 <= n <= 4096 or n%2 or not 0 <= args.coherence <= 1:
        ap.error("use even n in [4,4096], coherence in [0,1]")
    mult = multiplicities(n)
    print(f"Computation. On a whole sign code the pair ranks are {mult}.")
    print(f"Computation. At error below 1/2 the factor size must divide {gcd(*mult)}.")
    if n >= 8 and not n & (n-1):
        a = affine(n)
        print(f"Computation. Affine dimensions at n={n}: plus {a.plus}, minus {a.minus}.")
        print(f"Computation. The positive rate is {log2(a.plus)/n:.8f} bits per record.")
    p,b,d = phase_test(n,args.coherence)
    print(f"Computation. Balance probability {float(p):.9g}, sign bias {float(b):.9g},"
          f" conditional distance {float(d):.9g} (rounded).")
    print(f"Computation. A tree uses {n-1} fair bits for the relative sign law.")
    print(f"Computation. A crossing swap needs four shared labels in the tensor model"
          f" and at least {n-3} transmissions in the fixed schedule model.")


if __name__ == "__main__":
    main()
