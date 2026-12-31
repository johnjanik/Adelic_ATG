"""Independent numerical examples for the common-origin study. Run in this folder."""
import csv
from fractions import Fraction
from math import (cosh, exp, factorial, gcd, hypot, isclose, lcm, log, log10,
                  pi, sin, sqrt)
from random import Random

import numpy as np
from scipy.integrate import quad
from scipy.special import iv, jv


def check(condition, context):
    if not condition:
        raise ArithmeticError(context)


def near(a, b, tol=2.e-11):
    check(isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b))


def save(filename, names, rows):
    with open(filename + '.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(names.split())
        w.writerows(rows)


def unit3(n):
    while n % 3 == 0:
        n //= 3
    return 1 if n % 3 == 1 else -1


def symbol(q):
    return unit3(q.numerator) * unit3(q.denominator)


def labels():
    # Local units of scaled records. The identities hold before any window cut.
    count = 0
    for a in range(2, 257):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            q = Fraction(a, b)
            for j in [1, 2]:
                for k in [3, 18]:
                    for m in [9, 54]:
                        check(symbol(j*q)*symbol(k*q) == symbol(j*k), q)
                        check(symbol(m/(q*q)) == symbol(Fraction(m)), q)
                        check(symbol(q*q) == 1, q)
            count += 1
    check(count == 19947, count)
    print(f"Both signs preserved for {count} rational steps and all eight unit triples.")

    # Exact rational example in the isolated 3/2 cell, with both unit signs.
    for y3 in (9, 18):
        a0 = (Fraction(3, 5), Fraction(3, 5), Fraction(4, 5))
        y0 = (2, 2, y3)
        feasible = set()
        for q in (Fraction(n, 2) for n in range(1, 4)):
            ratios = (q, q, 1/(q*q))
            ok = True
            for x, y, scale in zip(a0, y0, ratios):
                u, v = x*scale, y*scale
                ok &= u <= 1 and v % lcm(*range(1, int(1/u)+1)) == 0
            if ok:
                feasible.add(q)
        check(feasible == {1, Fraction(3, 2)}, feasible)

    L = [1]
    for j in range(1, 73):
        L.append(lcm(L[-1], j))
    V = sum(1/(j*(j+1)*L[j]) for j in range(1, len(L)))
    Z = sum(log(1+1/j)/L[j] for j in range(1, len(L)))
    base = (log(2)/3-log(1.5)/6)*log(4/3)/(36*V*Z**2*(pi**2/6))
    check(base > .001405, base)

    def h(a, b):
        # Integrate the source trace in w=1/x shells, including a second
        # partition where floor(b*w/a) changes.
        total = 0
        for j in range(1, len(L)):
            for k in range(max(1, b*j//a), b*(j+1)//a+1):
                lo = max(Fraction(j), Fraction(k*a, b))
                hi = min(Fraction(j+1), Fraction((k+1)*a, b))
                if lo < hi:
                    index = lcm(L[j], b*L[k]//gcd(a, L[k]))
                    total += (1/lo-1/hi)/index
        return float(total)/V

    lam = h(3, 2)**2*h(9, 4)
    check(.00561345989990 <= lam <= .00561345989991, lam)
    print(f"V={V:.10f}, Z={Z:.10f}, isolated source={base:.10f}, each sign={base/2:.10f}.")
    print(f"Exchange weight at 3/2 = {lam:.14f}.")
    return lam


def locking(lam):
    rng = Random(456)
    for _ in range(300):
        n = rng.randrange(2, 11)
        s = sorted(rng.sample(range(1, 50), n))
        # The connected graph test allows arbitrary symmetric positive weights.
        W = np.array([[0 if x == y else lam*min(x,y)/max(x,y)
                       for x in s] for y in s])
        d = np.array([rng.uniform(-3, 3) for _ in range(n)])
        D = np.diag(d)
        norm = np.linalg.norm(D@W-W@D, 'fro')**2/2
        lap = np.diag((W**2).sum(axis=0))-W**2
        near(norm, d@lap@d)
        gap = np.linalg.eigvalsh(lap)[1]
        check(norm+1e-13 >= gap*sum((d-d.mean())**2), 'alignment gap')
    W = np.kron(np.eye(2), [[0, lam], [lam, 0]])
    def defect(d):
        D = np.diag(d)
        return np.linalg.norm(D@W-W@D, ord=2)
    near(defect([0, 0, 8, 8]), 0)
    near(defect([0, 8, 0, 8]), 8*lam)
    print(f"300 connected alignment forms passed. Two pairs, offset eight, defects 0 and {8*lam:.10f}.")


if __name__ == "__main__":
    locking(labels())
