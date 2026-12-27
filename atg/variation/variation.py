"""Adelic ATG 41. Two-prime height and variation, with the original source rates."""
import argparse
from functools import lru_cache
from math import ceil, erf, exp, floor, fsum, lcm, log, log1p, pi, sqrt

LEVELS = [1]
for k in range(1, 128):
    LEVELS.append(lcm(LEVELS[-1], k))
TERMS = [0.] + [log1p(1/k) / LEVELS[k] for k in range(1, 128)]
Z = fsum(TERMS)
PRIMES = tuple(p for p in range(2, 128)
               if all(p % j for j in range(2, int(sqrt(p))+1)))


def rate(p):
    return fsum(TERMS[p:])/Z


L2, L3 = log(2), log(3)
A2, A3 = rate(2), rate(3)
SIGMA2 = 2*(A2*L2**2 + A3*L3**2)


def sd3(all_primes=False):
    """Conditional standard deviation of the exponent at 3 in Theorem 5."""
    var = 2*fsum(rate(p)*log(p)**2 for p in PRIMES) if all_primes else SIGMA2
    return sqrt(2*A3*(1-2*A3*L3**2/var))


def limits(b=.15, tau=1., a=.2, all_primes=False):
    """Budget and heat formulas use two primes. Full rates only for uncut phase."""
    sd = sd3(all_primes)
    fraction = erf(a/(sqrt(2)*sd))
    result = dict(sd=sd, continuous=fraction, variation=8*A3*(1-fraction))
    if not all_primes:
        retained = erf(2*b/(sqrt(2)*sd*L3))
        heat = 1/sqrt(1+2*tau*(sd*L3/L2)**2)
        result.update(retained=retained, heat=heat,
                      cut_continuous=min(retained, fraction)/retained if retained else None)
    return result


@lru_cache(maxsize=20)
def difference(s, p):
    """Difference of two Poisson counts. Center each recurrence at its mode."""
    if not (1 <= s <= 16384 and p in (2, 3)):
        raise ValueError("Use 1 <= s <= 16384 and p equal to 2 or 3")
    mean = s*rate(p)
    lo = max(0, floor(mean-13*sqrt(mean+1)-30))
    hi = ceil(mean+13*sqrt(mean+1)+30)
    mode = floor(mean)-lo
    weights = [1.]*(hi-lo+1)
    for j in range(mode, 0, -1):
        weights[j-1] = weights[j]*(lo+j)/mean
    for j in range(mode, hi-lo):
        weights[j+1] = weights[j]*mean/(lo+j+1)
    norm = fsum(weights)**2
    law = {}
    for k in range(len(weights)):
        w = fsum(x*y for x, y in zip(weights, weights[k:]))/norm
        law[k] = law[-k] = w
    return law


@lru_cache(maxsize=10)
def rows(s):
    """Rows of the log band 0 <= log q < log 2, one for each exponent of 3."""
    two, three = difference(s, 2), difference(s, 3)
    result = []
    for j, w in three.items():
        i = -floor(j*L3/L2)
        height = max(max(i, 0)*L2+max(j, 0)*L3, max(-i, 0)*L2+max(-j, 0)*L3)
        result.append((height/sqrt(s), j, w*two.get(i, 0.)))
    return result


def band(s, b=.15, tau=1., a=.2):
    """Finite mass, retained fraction, leading heat statistic and central fraction."""
    data = rows(s)
    mass = fsum(w for u, j, w in data)
    return dict(scaled=sqrt(2*pi*s*SIGMA2)*mass,
                retained=fsum(w for u, j, w in data if u <= 2*b)/mass,
                heat=fsum(exp(-tau*(u/L2)**2)*w for u, j, w in data)/mass,
                central=fsum(w for u, j, w in data if abs(j) <= a*sqrt(s))/mass)


def variation(s, a=.2):
    """Direct two-prime sum (18) for K=1. All inputs of a shifted nonzero term count."""
    two, three = difference(s, 2), difference(s, 3)
    root = sqrt(s)
    def sign(j):
        return 1 if abs(j) <= a*root or j % 2 == 0 else -1
    def amp(i, j):
        return sqrt(two.get(i, 0.)*three.get(j, 0.))
    plain, parity, mixed = [], [], []
    for j in range(min(three)-1, max(three)+1):
        for i in range(ceil((-1-j*L3)/L2), floor((1-j*L3)/L2)+1):
            x, y, z = amp(i, j), amp(i+1, j), amp(i, j+1)
            step2 = A2*(y-x)**2
            plain.append(step2 + A3*(z-x)**2)
            parity.append(step2 + A3*(z+x)**2)
            mixed.append(step2 + A3*(z*sign(j+1)-x*sign(j))**2)
    c = sqrt(2*pi*s*SIGMA2)
    return dict(positive=c*fsum(plain), parity=c*fsum(parity), threshold=c*fsum(mixed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("table", "phase", "limits"))
    parser.add_argument("--b", type=float, default=.15, help="log budget / sqrt(s)")
    parser.add_argument("--tau", type=float, default=1., help="heat time times s")
    parser.add_argument("--a", type=float, default=.2, help="threshold / sqrt(s)")
    parser.add_argument("--s", type=int, help="one scale, between 1 and 16384")
    opts = parser.parse_args()
    if not (0 <= opts.b <= 20 and 0 <= opts.a <= 20 and 0 <= opts.tau <= 10000):
        parser.error("Use 0 <= a,b <= 20, 0 <= tau <= 10000")
    if opts.s is not None and not 1 <= opts.s <= 16384:
        parser.error("Use 1 <= s <= 16384")
    b, tau, a = opts.b, opts.tau, opts.a
    lim = limits(b, tau, a)
    if opts.mode == "limits":
        for title, result in (("Two active primes", lim),
                              ("All primes, uncut", limits(b, tau, a, True))):
            print(title)
            for k, v in result.items():
                print(f"{k:16s}", "undefined" if v is None else f"{v:.10f}")
        return
    scales = [opts.s] if opts.s else [4, 16, 64, 256, 1024, 4096, 16384]
    def line(s, values):
        print(f"{s:>6} " + " ".join(f"{x:11.7f}" for x in values))
    if opts.mode == "table":
        print("     s   band mass    retained   heat stat     central")
        for s in scales:
            line(s, band(s, b, tau, a).values())
        line("limit", [L2, lim["retained"], lim["heat"], lim["continuous"]])
    else:
        print("     s    positive      parity   threshold")
        for s in scales:
            line(s, variation(s, a).values())
        line("limit", [0., 8*A3, lim["variation"]])


if __name__ == "__main__":
    main()
