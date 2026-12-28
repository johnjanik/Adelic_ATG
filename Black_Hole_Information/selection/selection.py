"""BHI-05. Integer length estimates, charge routes and rational instruments.

Python 3.10+, standard library. This calculator evaluates controls directly.
It does not count the compilation of a Boolean formula into individual visits.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from math import comb, isqrt, log10, pi, sqrt
import sys

MODES = (0,2,5,6,14,15,18)


def ceiling_power_two(x: int) -> int:
    return 1 << (x-1).bit_length()


def length(q: int, b: int) -> dict:
    """Do not form n. Bound n between B^h and B^(h+1)."""
    if q<1 or b<2 or b%2:
        raise ValueError("q must be positive and b positive even")
    r=2*q*b+1
    a=ceiling_power_two(1+isqrt((q*r)**2*b-1))
    D=1+(r*a-1).bit_length()
    L=(1<<22)*r*r*a*D
    h,K=5*L,2*L+1
    v=(32*K-1).bit_length()
    f1=200*(3+(h+1)*v)+1
    f2=200*(1+f1.bit_length())+1
    radius=2*a*(2+f2)
    w=L//comb(r,2)
    low=log10(h)+log10(v*log10(2))
    high=log10(h+1)+log10(v*log10(2))
    return dict(r=r,a=a,L=L,h=h,B=2**v,window=w,radius=radius,
                ok=w>32*(radius+2*a+34),double_log=(low+high)/2,
                error_bound=180000/sqrt(b))


def lower(n: int) -> float | None:
    """Single-qubit error obstruction. None means the sign space is odd."""
    if n<2 or n%2:
        raise ValueError("use an even n>=2")
    m=n//2
    t=m-(1<<(m.bit_length()-1))
    return 1/sqrt(t) if t else None


def route_bound(charge: int, block: int) -> float:
    if min(charge,block)<1:
        raise ValueError("positive charge and block length required")
    d=1/(pi*sqrt(2*block))
    return (1-d)/(0.5-d+charge/(2*block))


def unmatched(x: list[int]) -> list[int]:
    ones,zeros=[],[]
    for i,bit in enumerate(x):
        if not bit:
            zeros.append(i)
        elif zeros:
            zeros.pop()
        else:
            ones.append(i)
    return ones+zeros


def reflection(x, t: int) -> tuple[int,...]:
    y=list(x)
    outside=unmatched(y[:t])
    zeros=sum(y[i]==0 for i in outside)
    for rank,i in enumerate(outside):
        y[i]=int(rank<zeros)
    return tuple(y)


def predicate(x, i: int, t: int) -> bool:
    """t is a length, i a zero-based position strictly before the last."""
    excess=0
    for k in range(i-1,-1,-1):
        excess+=2*x[k]-1
        if excess<0:
            return False
    excess=0
    for k in range(i+1,t-1):
        excess+=1-2*x[k]
        if excess<0:
            return False
    return True


def prefix_step(x,t,enabled=True):
    """Return a word, nontrivial exchanges and base exchange visits."""
    y=list(x)
    swaps=[]
    carrier=0
    for i in range(t-1):
        gate=predicate(y,i,t)
        if enabled and gate and y[i]!=y[t-1]:
            swaps.append((i,t-1))
        for target in (i,t-1,i):
            old=carrier+y[target]
            if enabled and gate:
                carrier,y[target]=y[target],carrier
            assert old==carrier+y[target]
        assert carrier==0 and predicate(y,i,t)==gate
    assert len(swaps)<=1
    return tuple(y),swaps,3*(t-1)


def route(bits,sign=1):
    x=tuple(bits)
    if len(x)<2 or len(x)%2 or set(x)-{0,1} or sign not in (-1,1):
        raise ValueError("use an even binary word and sign +/-1")
    balance=2*sum(x)==len(x)
    history=[]
    visits=0
    for t in range(len(x),1,-1):
        x,swaps,count=prefix_step(x,t,balance)
        history.append((t,x,swaps))
        visits+=count
    assert (2*sum(x)==len(x))==balance
    return x,sign if balance else 1,history,visits


def ranks(n: int) -> dict:
    if n<6 or n%2:
        raise ValueError("use even n>=6")
    m=n//2
    ell=m+1
    u=isqrt(m)
    u+=int(u*(u+1)<=m)
    d=2*u
    return dict(effect=ell+1, general=2*m+(5 if m%2 else 1),
                old_kept=(ell+d)**2, old_traced=ell**2+2*ell+d*d,
                traced_class_lower=ell**2+4*ell-1,
                paired_traced=ell**2+4*ell-1 if ell%2 else None,
                paired_kept=4*ell**2 if ell%2 else None)


def difference_counts(modes=MODES, period=20):
    return [sum((i-j)%period==k for i in modes for j in modes)
            for k in range(period)]


def eighteen():
    """A finite obstruction to six modes at period 18."""
    return [(a,b,sum(k>0 for k in difference_counts((0,9,a,-a,b,-b),18)))
            for a,b in combinations(range(1,9),2)]


def average_power(x: int) -> F:
    """Mean of exp(2 pi i x j / 20) over units j, using inclusion-exclusion."""
    return F(20*(x%20==0)-10*(x%10==0)-4*(x%4==0)+2*(x%2==0),8)


def kernel20() -> list[list[F]]:
    """A rational Gram matrix in residue order 0,...,19."""
    counts=difference_counts()
    assert min(counts)>0
    terms=[(i,j,F(1,40*counts[(i-j)%20])) for i in MODES for j in MODES if i!=j]
    mean=[average_power(x) for x in range(20)]
    def entry(t,u):
        return sum(weight*(mean[(i*(t-u))%20]-mean[(i*t-j*u)%20]
                           -mean[(j*t-i*u)%20]+mean[(j*(t-u))%20])
                   for i,j,weight in terms)
    return [[entry(t,u) for u in range(20)] for t in range(20)]


def rational_gram_rows(mat):
    """Return repeated rows in compressed form (multiplicity, row).

    For rows r with multiplicity mu, sum mu*r^T r equals mat.
    """
    A=[list(map(F,row)) for row in mat]
    rows=[]
    while any(any(row) for row in A):
        i=next(i for i in range(len(A)) if A[i][i]>0)
        r=A[i][:]
        p=r[i]
        rows.append((p.numerator*p.denominator,[x/p.numerator for x in r]))
        A=[[v-s*t/p for v,t in zip(row,r)] for row,s in zip(A,r)]
    return rows


# Small exact sums of squares for the six positive pivots. Each tuple
# replaces that many repeated identical rows by a few scaled rows.
SQUARES={1:(1,),172785600:(8,13144,144,8),7919340:(2806,202,70),
         8976:(92,16,16),60333:(244,26,11),80444:(2,282,30,4)}


def kraus_table():
    """Corrections in addition to A_{s,0}=M_s, numbered from one."""
    yield ["coordinate",*[f"residue_{i}" for i in range(20)]]
    j=0
    for mult,row in rational_gram_rows(kernel20()):
        scales=SQUARES[mult]
        assert sum(a*a for a in scales)==mult
        for k in scales:
            j+=1
            yield [j,*[a*k/2 for a in row]]


def flag_success(contrast: F,k: int) -> F:
    if abs(contrast)>1 or k<=0:
        raise ValueError("use a contrast in [-1,1] and a positive repetition count")
    return ((1+abs(contrast))/2)**k


def fidelity(contrast: F) -> F:
    """Optimal entanglement fidelity on a balanced branch, fair uniform contrast."""
    if abs(contrast)>1:
        raise ValueError("use a contrast in [-1,1]")
    return (1+contrast**2)/2


def table():
    keys=list(ranks(6))
    yield ["n","sign_valuation","one_qubit_error_lower",*keys]
    for n in range(6,258,2):
        lo=lower(n)
        yield [n,(n//2).bit_count()-1,"" if lo is None else f"{lo:.10f}",
               *["" if v is None else v for v in ranks(n).values()]]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--qubits",type=int,default=2**20)
    ap.add_argument("--bits",default="1100")
    ap.add_argument("--table",action="store_true")
    ap.add_argument("--gram",action="store_true",help="emit the 18 rational Kraus corrections")
    args=ap.parse_args()
    if args.table:
        csv.writer(sys.stdout,lineterminator="\n").writerows(table())
        return
    if args.gram:
        out=csv.writer(sys.stdout,lineterminator="\n")
        out.writerows(kraus_table())
        return
    if not 2<=args.qubits<=2**40 or args.qubits%2:
        ap.error("choose an even number of qubits between 2 and 2^40")
    if len(args.bits)%2 or not 2<=len(args.bits)<=128 or set(args.bits)-set("01"):
        ap.error("use a binary word of even length between 2 and 128")
    p=length(args.qubits,args.qubits**2)
    print(f"Computation. log10(log10 n) about {p['double_log']:.6f}. "
          f"Margins pass: {p['ok']}. Error bound {p['error_bound']:.7g} (rounded).")
    x,phase,h,v=route(map(int,args.bits),-1)
    print(f"Computation. {args.bits} becomes {''.join(map(str,x))} with phase {phase}. "
          f"{v} base exchange visits, excluding predicate costs.")
    print(f"Computation. One-unit carrier, blocks of 72. Asymptotic visit ratio "
          f"at least {route_bound(1,72):.6f} (rounded).")
    print(f"Computation. Half contrast, a single fair sign. Best reporting accuracy "
          f"{flag_success(F(1,2),1)}, optimal entanglement fidelity {fidelity(F(1,2))}.")
    print(f"Computation. Rank data at 32 records {ranks(32)}")
    print(f"Computation. Period-20 modes give {(17+len(MODES))**2} retained and "
          f"{17**2+34+len(MODES)**2} traced. "
          f"Maximum differences covered at period 18 with six modes: {max(x[2] for x in eighteen())}.")


if __name__=="__main__":
    main()
