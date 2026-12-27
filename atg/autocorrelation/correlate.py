"""Adelic ATG 43. Fixed pair laws, symmetric decisions and modular scores."""
import argparse
from fractions import Fraction
from functools import lru_cache
from math import comb, cos, exp, fsum, isqrt, lcm, log, log1p, pi, sqrt

WINDOW = 127
SCALES = [2**i for i in range(1, 10)]
LIMIT = sqrt(2/pi)*exp(-.5)


def pair(b):
    """The three tests for F_b and the optimal exponential base if possible."""
    return dict(positive=abs(b) <= .5, autocorrelation=b >= 0,
                extendible=0 <= b <= .25, bounded=b == 0,
                base=1+2*sqrt(b) if 0 <= b <= .25 else None)


def event(n):
    """Exact fair-sign event and pair response in (23), using both tails."""
    if not 2 <= n <= 4096:
        raise ValueError("use 2 <= n <= 4096")
    h = (n+isqrt(n))//2+1
    count = comb(n, h)
    total = count
    for j in range(h+1, n+1):
        count = count*(n+1-j)//j
        total += count
    den = 2**(n-1)
    p = Fraction(total, den)
    kappa = Fraction(comb(n-2, h-2)-comb(n-2, h-1), den)
    return p, kappa


def trace_limit(p):
    return -p*log(p) if 0 < p < 1 else 0.


def state_limit(p, q):
    if not 0 < p < 1:
        return 0.
    r = 1/q
    m = r/(1-r)
    k = int(-log(p)/log(q))
    return (p*(k-m) + r**(k+1)/(1-r))/sqrt(m*(1+m))


@lru_cache(maxsize=32)
def paths(q, state=False, cutoff=WINDOW):
    """(length, mass per eigenvalue), d, for the path spectrum on page 23."""
    if not 2 <= q <= cutoff:
        raise ValueError("q outside finite window")
    level, weights = 1, [0.]
    for n in range(1, cutoff+1):
        level = lcm(level, n)
        weights.append((log1p(1/n) if state else 1/(n*(n+1)))/level)
    norm = fsum(weights)
    masses = []
    t = 1
    while t <= cutoff:
        forward = fsum(weights[t:])/norm
        masses.append(forward**2/(t if state else 1))
        t *= q
    d = sqrt(masses[1])
    masses += [0., 0.]
    result = [(j+1, masses[j]-2*masses[j+1]+masses[j+2])
              for j in range(len(masses)-2)]
    return result, d


@lru_cache(maxsize=32)
def spectrum(q, state=False, cutoff=WINDOW):
    chains, d = paths(q, state, cutoff)
    atoms = []
    for length, weight in chains:
        for j in range(1, length+1):
            x = 0. if 2*j == length+1 else cos(pi*j/(length+1))/d
            atoms.append((x, weight))
    return tuple(sorted(atoms, reverse=True))


def two_upper(p, q, state=False):
    """Upper tail of the symmetric two-arm spectrum, with atom splitting."""
    left = min(p, 1-p)
    value = 0.
    for x, mass in spectrum(q, state):
        if x <= 0 or left <= 0:
            break
        used = min(mass, left)
        value += x*used
        left -= used
    return value


def scores(p, q):
    return dict(trace_two=two_upper(p, q), trace_max=trace_limit(p),
                trace_min=-trace_limit(1-p), arithmetic_two=two_upper(p, q, True),
                arithmetic_max=state_limit(p, q), arithmetic_min=-state_limit(1-p, q))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pair", "decision", "scores"))
    parser.add_argument("--b", type=Fraction, default=Fraction(1, 8))
    parser.add_argument("--n", type=int, help="replica count between 2 and 4096")
    parser.add_argument("--p", type=float, default=.5, help="acceptance probability")
    parser.add_argument("--q", type=int, choices=(2, 3, 4, 5), default=3, help="marked integer")
    o = parser.parse_args()
    if not (0 <= o.p <= 1 and abs(o.b) <= 1 and (o.n is None or 2 <= o.n <= 4096)):
        parser.error("use p in [0,1], b in [-1,1] and n in [2,4096]")
    if o.mode == "pair":
        for label, result in pair(o.b).items():
            print(f"{label:18s}", "unavailable" if result is None else result)
    elif o.mode == "decision":
        print("    n    tail mass      kappa      n*kappa       b2          b3 (relative sign)")
        for n in ([o.n] if o.n else SCALES):
            p, k = event(n)
            print(f"{n:5d}", *(f"{float(x):11.8f}" for x in (p, k, n*k, k/64, -k/64)))
            if o.n and n <= 128:
                print("Exact tail probability", p, "and kappa", k)
        print(f"Limit of n*kappa {LIMIT:.10f}")
    else:
        for label, result in scores(o.p, o.q).items():
            print(f"{label:18s} {result: .10f}")


if __name__ == "__main__":
    main()
