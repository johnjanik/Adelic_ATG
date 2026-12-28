"""BHI-04. Finite certificates, a reversible carrier simulator and cost bounds.

The large parameters use integer arithmetic. n itself is never materialized.
This script uses the standard library. Run check_whole.py for matrix tests.
"""
from __future__ import annotations
import argparse
import csv
import sys
from math import comb, isqrt, log10, log2
from fractions import Fraction


def parameters(q: int) -> dict:
    """Bounds on the margins in pp. 7-10, with pi < 22/7.

    n < B^(h+1) and N <= 3n+h < 4 B^(h+1). Use ceil log2 in place
    of the natural logarithm for conservative bounds on the table sizes.
    """
    if q < 2 or q % 2:
        raise ValueError("q must be positive and even")
    b = q**4
    r = 2*q*b+1
    a = r**4
    L = r**20
    h, K = 5*L, 2*L+1
    v = (32*K-1).bit_length()
    w = L//comb(r, 2)
    c = 16
    mult = 8*(2*a+1)**2
    first = mult*(3+v*(h+1))
    second = mult*(first.bit_length()+1)
    radius = a*(2+second)
    error = 128*q*(Fraction(24*c, q**2)+Fraction(q**2*r*16*22*c, 7*a))
    return dict(q=q, b=b, r=r, a=a, L=L, h=h, K=K, B=1 << v,
                window=w, radius_upper=radius, margin_ok=w > 32*(radius+a+2*c+2),
                log10_log10_n=log10(h)+log10(v*log10(2)),
                valuation=h*K.bit_count()+(K-1).bit_count()-1,
                error_upper=error)


def costs(n: int) -> tuple[int, int, int]:
    """Ranks for effect, general-instrument lower bound and chosen update."""
    if n < 2 or n % 2:
        raise ValueError("n must be even and positive")
    m = n//2
    need = (m+1)//2
    t = (1+isqrt(1+8*need))//2
    t += int(comb(t, 2) < need)
    return m+2, m+1-int(m%2 == 0)+max(t, 3), 4*(m+1)**2


def residues(n: int) -> tuple[int, int, int, int]:
    """The two moduli, kept-register rank and traced rank on pp. 19-20."""
    if n < 6 or n % 2:
        raise ValueError("the residue construction uses even n >= 6")
    m=n//2
    u=isqrt(m)
    if u*(u+1)<=m:
        u+=1
    d=2*u
    l=m+1
    return u,u+1,(l+d)**2,l*l+2*l+d*d


def transport(active: int, capacity: int) -> tuple[int, int]:
    """Integral lower bounds for sweeps and line distance on p. 12."""
    if active < 2 or active % 2 or capacity < 1:
        raise ValueError("use an even active count and positive capacity")
    return ((active+2*capacity-1)//(2*capacity),
            sum((2*min(i,active-i)+capacity-1)//capacity for i in range(1,active)))


def parity(n: int, contrast: Fraction) -> tuple[Fraction, Fraction, Fraction]:
    """Fair effects (I +/- contrast G)/2. Third output is the loss on balance
    as trace distance to the ideal positive branch, for the positive flag."""
    if n < 2 or n%2 or abs(contrast) > 1:
        raise ValueError("use an even n >= 2 and contrast in [-1,1]")
    p = comb(n,n//2)*Fraction(2,9)**(n//2)
    return p, (1+contrast)/2, (1-contrast)/2


def blocks(x: list[int], depth: int) -> list[tuple[int, ...]]:
    """Ranks are zero based. A direct oracle for the Boolean predicates."""
    row = [(j,) for j in range(len(x))]
    for _ in range(depth):
        row = [a+b for a,b in zip(row[::2],row[1::2]) if x[a[0]] == x[b[0]]]
    return row


class Carrier:
    """Exact control simulation, with predicates evaluated classically.

    The recursive program exercises both borrowed-bit values. Python computes
    the read-only predicates directly. Counters count only the base exchange
    visits, excluding the Boolean-test programs on p. 14.
    """
    def __init__(self, bits):
        self.x = list(bits)
        self.controls = [0,0]
        self.charge = 0
        self.visits = 0
        self.initial = sum(self.x)

    def visit(self, index, enabled):
        self.visits += 1
        if enabled:
            self.charge, self.x[index] = self.x[index], self.charge
        assert self.charge+sum(self.x) == self.initial

    def exchange(self, depth, j, k, control):
        """Exchange ranks j<k under the indicated control. Borrow the other."""
        n = len(self.x)
        if depth == 0:
            if k < n:
                for i in (j,k,j):
                    self.visit(i,self.controls[control])
            assert self.charge == 0
            return
        if k >= n >> depth:
            return
        g = 1-control
        def test(a,b):
            row = blocks(self.x,depth-1)
            good = [u for u in range(len(row)//2)
                    if self.x[row[2*u][0]] == self.x[row[2*u+1][0]]]
            return int(k < len(good) and (good[j],good[k]) == (a,b))
        for a in range(n >> depth):
            for b in range(a+1,n >> depth):
                old = self.controls[:]
                for _ in range(2):
                    self.controls[g] ^= self.controls[control]*test(a,b)
                    self.exchange(depth-1,2*a,2*b,g)
                    self.exchange(depth-1,2*a+1,2*b+1,g)
                assert self.controls == old

    def run(self, sign=1):
        n = len(self.x)
        if n%2 or n < 2 or sign not in (1,-1):
            raise ValueError("need an even length and a sign")
        self.controls[0] = int(self.initial == n//2)
        for d in range(n.bit_length()-1):
            for i in range(0,(n >> d)-1,2):
                self.exchange(d,i,i+1,0)
        phase = sign if self.controls[0] else 1
        self.controls[0] ^= int(sum(self.x) == n//2)
        assert self.controls == [0,0] and self.charge == 0
        return tuple(self.x), phase


def table():
    yield ["records","effect_rank","general_rank_lower","update_rank",
           "effect_bits","update_bits","balance_probability",
           "modulus_u","modulus_v","kept_residue_rank","traced_residue_rank"]
    for n in range(2,258,2):
        a,b,c = costs(n)
        yield [n,a,b,c,f"{log2(a):.10f}",f"{log2(c):.10f}",
               f"{float(parity(n,Fraction(1))[0]):.10e}",
               *(residues(n) if n>=6 else [""]*4)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table",action="store_true")
    ap.add_argument("--qubits",type=int,default=65536)
    ap.add_argument("--records",type=int,default=32)
    ap.add_argument("--bits",default="00111100")
    args = ap.parse_args()
    if args.table:
        csv.writer(sys.stdout,lineterminator="\n").writerows(table())
        return
    if not 2 <= args.qubits <= 2**32 or args.qubits%2:
        ap.error("use even qubits between 2 and 2^32")
    if not 2 <= args.records <= 4096 or args.records%2:
        ap.error("use even records between 2 and 4096")
    if not 2 <= len(args.bits) <= 12 or len(args.bits)%2 or set(args.bits)-set("01"):
        ap.error("use 2 to 12 bits of even length for the carrier")
    p = parameters(args.qubits)
    print(f"Computation. {p['q']} protected qubits. log10(log10 n) about "
          f"{p['log10_log10_n']:.4f}. Window margins verified: {p['margin_ok']}.")
    if p["margin_ok"]:
        print(f"Computation. Error bound {float(p['error_upper']):.10g} (rounded).")
    a,b,c = costs(args.records)
    print(f"Computation. At {args.records} records the effect has rank {a}, "
          f"the full update needs at least {b}, and the chosen update has rank {c}.")
    if args.records>=6:
        u,v,x,y=residues(args.records)
        print(f"Computation. Residues mod {u},{v} give rank {x} with the register "
              f"and {y} on tracing it.")
    carrier = Carrier(map(int,args.bits))
    out,phase = carrier.run(-1)
    print(f"Computation. Negative sign. {args.bits} -> {''.join(map(str,out))}, "
          f"phase {phase}, carrier {carrier.charge}. Excludes predicate costs.")


if __name__ == "__main__":
    main()
