"""BHI-08. Arithmetic transport, finite replica tests and clean charge controls."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import atanh, comb, fsum, lcm, log, log1p, log2
import sys


def clock():
    ell, terms = 1, []
    for j in range(1, 81):
        ell = lcm(j, ell)
        terms.append(1/(j*(j+1)*ell))
    return 1/(24*fsum(terms)**2)


GAMMA = clock()
LAM = GAMMA**2
LOW = ((1+GAMMA)*log1p(GAMMA)+(1-GAMMA)*log1p(-GAMMA))/2
HIGH = GAMMA*atanh(GAMMA)/2


def ternary(z):
    return ((1+2*z)*log1p(2*z)+2*(1-z)*log1p(-z))/3


TRIPLE = ternary(LAM)-ternary(-LAM/2)


def pointer(phases, multiplier, digits=3):
    """Static average, data signal, and retained fraction of a translated graph."""
    units = tuple(range(1, 2**digits, 2))
    if multiplier % 2 == 0 or len(phases) != len(units):
        raise ValueError("use an odd unit and a phase at every unit")
    mean = sum(phases)/len(units)
    shift = sum(phases[(multiplier*u % 2**digits)//2]*complex(phases[i]).conjugate()
                for i,u in enumerate(units))/len(units)
    return mean, abs(mean)**2, shift


def size(q):
    if q < 3 or not q % 2:
        raise ValueError("the survivor count must be odd and at least three")
    k = q//2
    return k, k*(k+1)


def lower(q):
    k, a = size(q)
    # Probability of a mixed triple is 3 a / [q (q-1)].
    return (q//3)*2*a*TRIPLE/(q*(q-1))


def upper(q):
    k, a = size(q)
    return 2*atanh(GAMMA)*a/(q+1-k)


def deficit(q, j):
    k, a = size(q)
    if not 0 <= j <= k:
        raise ValueError("degree outside slice")
    return Q(j*(q+1-j), a)


@lru_cache(maxsize=36)
def johnson(q):
    """Exact integer eigenvalues of all distance matrices, rows indexed by lift."""
    k, _ = size(q)
    return tuple(tuple(sum((-1)**i * comb(j, i)*comb(k-j, h-i)*comb(q-k-j, h-i)
                           for i in range(min(j, h)+1))
                       for h in range(k+1)) for j in range(k+1))


@lru_cache(maxsize=48)
def kernels(q):
    rows = johnson(q)
    return tuple(tuple(Q(x, v) for x,v in zip(row, rows[0])) for row in rows)


def mult(q):
    return tuple(comb(q, j)-(comb(q, j-1) if j else 0)
                 for j in range(q//2+1))


def output(q, factors):
    """Ordinary spectral values times d, evaluated on the smaller weight."""
    k, _ = size(q)
    if len(factors) < k+1:
        raise ValueError("need every distance multiplier")
    coeff = [LAM**h*float(factors[h]) for h in range(k+1)]
    return tuple(fsum(t*v for t,v in zip(row, coeff)) for row in johnson(q))


@lru_cache(maxsize=36)
def base(q):
    return output(q, (1,)*(q//2+1))


def loss(q, b):
    a = base(q)
    dim = comb(q,q//2)
    return fsum((w/dim)*(x*log(x)-y*log(y)) for w,x,y in zip(mult(q),a,b))


@lru_cache(maxsize=64)
def extremes(q, big):
    size(q)
    size(big)
    if q > big:
        raise ValueError("extension must contain the observed weight")
    return tuple((deficit(big, j), output(q, row)) for j,row in enumerate(kernels(big)))


def minimum(q, big, delta):
    """Global minimum conditional loss via all feasible vertices (floating nats)."""
    delta = Q(str(delta))
    vertices = extremes(q,big)
    if not 0 <= delta <= vertices[-1][0]:
        raise ValueError("infeasible deficit")
    if q == 3:  # One nonzero distance, so every representation gives the same output.
        return loss(q, output(q,(1,1-delta))),0,big//2,delta/vertices[-1][0]
    best = None
    for i,(u,vi) in enumerate(vertices):
        if u == delta:
            row = loss(q,vi),i,i,Q(0)
            best = row if best is None else min(row,best)
        if u >= delta:
            break
        for j,(v,vj) in enumerate(vertices):
            if v <= delta:
                continue
            p = (delta-u)/(v-u)
            out = tuple((1-float(p))*a+float(p)*b for a,b in zip(vi,vj))
            row = loss(q,out),i,j,p
            best = row if best is None else min(row,best)
    return best


def slope(q, big):
    return min((loss(q,b)/(q*float(u)),j) for j,(u,b) in
               enumerate(extremes(q,big)) if u)


def table():
    yield ["survivors", "extension", "delta", "min_nats", "degree_a", "degree_b",
           "weight_b", "triple_floor", "best_slope_per_survivor", "slope_degree"]
    for q in (3,5,7,15,31,63):
        for big in sorted({q, 2*q+1, 127}):
            c,j = slope(q,big)
            for d in [Q(1,q), Q(1,4), Q(1,2), Q(3,4), Q(1)]:
                l,i,h,p = minimum(q,big,d)
                yield [q,big,d,format(l,'.12g'),i,h,p,
                       format(lower(q)*float(d),'.12g'),format(c,'.12g'),j]


ROUTE = (0, 1, 2, 3, 0, 2, 3, 0, 2, 3, 1)
PROGRAM = "ABCACDDDCCE"
GATES = {key:tuple(map(int, line)) for key,line in zip(
    "ABCDE", ("03216547","04263517","04216537","03261547","24061735"))}


def trajectory(bits, gates=None, route=ROUTE):
    if gates is None:
        gates = [GATES[key] for key in PROGRAM]
    if len(gates) != len(route):
        raise ValueError("supply exactly one joint gate per visit")
    data = list(bits)
    state, phase = 0, -1
    seen = set()
    history = []
    for i,gate in zip(route, gates):
        if i not in seen:
            phase *= 1-2*data[i]
            seen.add(i)
        state, data[i] = divmod(gate[2*state+data[i]], 2)
        history.append(("".join(map(str,data)), format(state, "02b"), phase))
    return history


def histories():
    yield ["input", "visit", "site", "gate", "data", "controller", "phase"]
    for w in product((0,1), repeat=4):
        if 1 <= sum(w) <= 3:
            for t,(data,ctrl,phase) in enumerate(trajectory(w)):
                yield ["".join(map(str,w)),t+1,ROUTE[t]+1,PROGRAM[t],data,ctrl,phase]


def query_floor(n, r=0, c=1):
    if n < 2 or n % 2 or c < 1 or r < 0:
        raise ValueError("use even N >= 2, record bits >= 0, charge >= 1")
    R = r+n-log2(comb(n,n//2))
    return sum(max(0., n/(4*t+1)-R) for t in range(n+1))/c.bit_length()


def moduli(n):
    """The small moduli suffice to test zero on [-n,n]."""
    if n < 1:
        raise ValueError("positive bound required")
    last, v = 1, 1
    while v <= n:
        last += 1
        v = lcm(v,last)
    return tuple(range(2,last+1))


def zero(x, n):
    if abs(x) > n:
        raise ValueError("count exceeds the promised bound")
    return all(x % m == 0 for m in moduli(n))


def guard(bits, i, t):
    """Test every nonempty partial sum, with t the zero-based last bit."""
    n = len(bits)
    failures = 0
    for indices, sign in [(range(i-1,-1,-1), 1), (range(i+1,t), -1)]:
        v = 0
        for j in indices:
            v += sign*(2*bits[j]-1)
            failures += zero(v+1,n)
    return zero(failures,n)


def cross(bits):
    """Logical simulation of the compiled rule. No matrices of rotations."""
    word = list(bits)
    n = len(word)
    if n%2 or abs(sum(bits)-n//2)>1:
        raise ValueError("outside three-weight promise")
    active = (sum(bits)-n//2)%2 == 0
    for t in range(n-1,0,-1):
        for i in range(t):
            if active and guard(word,i,t):
                word[t],word[i] = word[i],word[t]
                assert guard(word,i,t)
    return tuple(word)


# Occupation sectors in the (charge, neutral, site) order
ONE = [1, 3, 4, 6]  # 001,011,100,110


def canonical(seq):
    view = {}
    return tuple(view.setdefault(i, len(view)) for i in seq)


def routes(n, t):
    """One representative up to site renaming and reversal, without repeats."""
    def rec(seq, size):
        if t-len(seq) < n-size:
            return
        if len(seq) == t:
            last_first = seq.index(n-1)
            if len(set(seq[last_first:])) == n and seq <= canonical(seq[::-1]):
                yield seq
            return
        for site in range(min(size+1, n)):
            if not seq or site != seq[-1]:
                yield from rec(seq+(site,), max(size, site+1))
    return rec((), 0)


def solve(route, n=4, solver="cadical195", gauge=True):
    from pysat.solvers import Solver
    from pysat.formula import IDPool
    var = IDPool().id
    gates, clauses = [], []
    for j in range(len(route)):
        z = {(a,b):var((j,a,b)) for a in range(8) for b in range(8)
             if (a in ONE and b in ONE) or
             (not gauge and a not in ONE and a//4+a%2 == b//4+b%2)}
        gates.append(z)
        for a in (ONE if gauge else range(8)):
            group=[b for u,b in z if a==u]
            clauses.append([z[a,b] for b in group])
            for b,c in combinations(group, 2):
                clauses.append([-z[b,a],-z[c,a]])
    # Unit literal for a known bit. The last neutral bit may be relabeled.
    one = var("true")
    clauses.append([one])
    clean = var("clean") if gauge else -one
    def match(address, bits):
        return [v if address >> (2-j) & 1 else -v for j,v in enumerate(bits)]

    for word in product((0,1),repeat=n):
        if abs(sum(word)-n//2)>1:
            continue
        f = sum(word) == n//2
        c,b = -one,-one
        sites = [one if bit else -one for bit in word]
        for j,i in enumerate(route):
            start = c,b,sites[i]
            c,b,sites[i] = [var((word,j,k)) for k in range(3)]
            for a in range(8):
                wrong = [-v for v in match(a,start)]
                for dest in [b for u,b in gates[j] if a==u] or [a]:
                    guard = wrong+([-gates[j][a,dest]] if (a,dest) in gates[j] else [])
                    for v in match(dest, (c,b,sites[i])):
                        clauses.append(guard+[v])
        clauses.extend([[-c],[-b,clean],[b,-clean]])
        for i,v in enumerate(sites):
            clauses.append([v if word[i]^f else -v])
    with Solver(name=solver, bootstrap_with=clauses) as sat:
        if not sat.solve():
            return None
        model=set(sat.get_model())
    table = []
    for z in gates:
        new = list(range(8))
        for (a,b),literal in z.items():
            if literal in model:
                new[a]=b
        table.append(tuple(new))
    if clean in model:
        table[-1]=tuple(a ^ 2 for a in table[-1])
    return table



def audit():
    """Optional synthesis audit. Requires python-sat, tested with 1.9.dev28."""
    for solver, gauge in (("cadical195",True),("minisat22",False)):
        for t in range(7,11):
            count = 0
            for route in routes(4,t):
                count += 1
                if solve(route,solver=solver,gauge=gauge) is not None:
                    raise RuntimeError(f"unexpected shorter solution {route}")
            print(solver, "visits", t, "infeasible schedules", count, flush=True)
        sol = solve(ROUTE,solver=solver,gauge=gauge)
        if sol is None:
            raise RuntimeError("eleven-visit schedule unexpectedly rejected")
        for w in product((0,1),repeat=4):
            if 1 <= sum(w) <= 3:
                result = trajectory(w,sol)[-1]
                if result != trajectory(w)[-1]:
                    raise RuntimeError(f"invalid synthesis for {w}")
        print(solver, "verified eleven-visit solution",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q",type=int,default=31)
    parser.add_argument("--extension",type=int)
    parser.add_argument("--delta",type=Q,default=Q(3,4))
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--table", action="store_true")
    group.add_argument("--histories", action="store_true")
    group.add_argument("--search", action="store_true")
    args = parser.parse_args()
    if args.search:
        audit()
        return
    if args.table or args.histories:
        csv.writer(sys.stdout,lineterminator="\n").writerows(
            table() if args.table else histories())
        return
    q=args.q
    big=q if args.extension is None else args.extension
    if not 3 <= q <= big <= 127 or not q%2 or not big%2:
        parser.error("use odd sizes 3 <= q <= extension <= 127")
    if not 0 <= args.delta <= deficit(big,big//2):
        parser.error("infeasible deficit for this extension")
    value,i,j,p=minimum(q,big,args.delta)
    print(f"Computation. Observed {q}, extension {big}, deficit {args.delta}")
    print(f"Computation. Minimum loss {value:.12g} nats at degrees {i},{j}, second weight {p}")
    print("Computation. Single-size bounds", *(v*float(args.delta) for v in (lower(q),upper(q))))
    print("Computation. Sharp large-size slopes", LOW, HIGH, 2*HIGH)
    for record in histories():
        if record[0]=="0011":
            print("Computation.", *record)


if __name__=="__main__":
    main()
