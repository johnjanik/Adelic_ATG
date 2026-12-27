"""Adelic ATG 42. Coherent readout, paired preparations and arithmetic source loss."""
import argparse
from functools import lru_cache
from math import (ceil, cos, exp, floor, fsum, gcd, lcm, log, log1p, pi, radians,
                  sin, sqrt)

LEVELS = [1]
for k in range(1, 128):
    LEVELS.append(lcm(LEVELS[-1], k))
TERMS = [0.] + [log1p(1/k) / LEVELS[k] for k in range(1, 128)]
Z = fsum(TERMS)


def rate(p):
    return fsum(TERMS[p:])/Z


L2, L3 = log(2), log(3)
A2, A3 = rate(2), rate(3)
SIGMA2 = 2*(A2*L2**2 + A3*L3**2)


SCALES = [4**i for i in range(1, 8)]
SHIFTS = {1: (-2, 1), 5: (-8, 5), 12: (-19, 12), 41: (-65, 41)}


def pointer(theta=45, phase=0):
    """Accepted output of an equal control superposition. Angles in degrees."""
    t, z = radians(theta), cos(radians(phase))
    a, b = cos(t), sin(t)
    d = a*a + A3*b*b
    return dict(success=d/2, idle=(1+2*a*b*z)/2, signal=A3*a*b*z/d)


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


@lru_cache(maxsize=16)
def bridge(s, p):
    law = difference(s, p)
    norm = fsum(w*w for w in law.values())
    return {j: w*w/norm for j, w in law.items()}


@lru_cache(maxsize=12)
def components(s):
    """Two-prime version of (9) on |log q| <= 1, separating the cross term."""
    two, three = bridge(s, 2), bridge(s, 3)
    def amp(i, j):
        return sqrt(two.get(i, 0.)*three.get(j, 0.))
    positive, cross = [], []
    for j in range(min(three)-1, max(three)+1):
        for i in range(ceil((-1-j*L3)/L2), floor((1-j*L3)/L2)+1):
            x, y, z = amp(i, j), amp(i+1, j), amp(i, j+1)
            positive.append(A2*(y-x)**2+A3*(z-x)**2)
            cross.append(2*A3*x*z)
    scale = sqrt(pi*s*SIGMA2)
    return scale*fsum(positive), scale*fsum(cross)


def paired(s, phase=180):
    """Common phases cancel. Changing one arm leaves the relative angle."""
    same, cross = components(s)
    loss = 1-cos(radians(phase))
    return dict(same=same, relative=same+cross*loss, limit=4*A3*loss)


def band_index(j):
    return -floor(j*L3/L2)


@lru_cache(maxsize=None)
def source_log(j):
    """log psi(P_q) in 1 <= q < 2, q = 2**i 3**j, using depths through log 128."""
    i = band_index(j)
    d = 2**max(0, -i)*3**max(0, -j)
    a = 2**max(0, i)*3**max(0, j)
    parts = []
    for n in range(1, len(LEVELS)):
        # t in [n,n+1) meets at most two consecutive [k*q,(k+1)*q).
        for k in (n*d//a, n*d//a+1):
            lo, hi = max(n*d, k*a), min((n+1)*d, (k+1)*a)
            if k > 0 and hi > lo:
                u = LEVELS[n]//gcd(LEVELS[n], d)
                v = LEVELS[k]//gcd(LEVELS[k], a)
                parts.append(log1p((hi-lo)/lo)/lcm(u, v))
    return log(fsum(parts)/Z)-log(d)


def correlate(rows, delta, shift):
    """Return the normalized overlap with the literal rational shift."""
    di, dj = SHIFTS[shift]
    data = {j: w*exp(delta*source_log(j)) if delta else w
            for j, w in rows if w > 0}
    return fsum(w*data.get(j+dj, 0.) for j, w in data.items()
                if band_index(j)+di == band_index(j+dj))/fsum(w*w for w in data.values())


@lru_cache(maxsize=12)
def rows(s):
    """k_s is proportional to the product of two unsquared probabilities."""
    two, three = difference(s, 2), difference(s, 3)
    return [(j, w*two.get(band_index(j), 0.)) for j, w in three.items()]


@lru_cache(maxsize=96)
def overlap_limit(delta, shift):
    di, dj = SHIFTS[shift]
    if delta == 0:
        return max(0., 1-abs(di*L2+dj*L3)/L2)
    if not .05 <= delta <= 1.:
        raise ValueError("Use delta = 0 or .05 <= delta <= 1")
    return correlate(((j, 1.) for j in range(-700, 701)), delta, shift)


def overlap(s, delta=.5, shift=5):
    return dict(ideal=correlate(rows(s), 0, shift), actual=correlate(rows(s), delta, shift),
                limit=overlap_limit(delta, shift))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pointer", "pair", "loss"))
    parser.add_argument("--phase", type=float, help="degrees, default 0 for pointer and 180 for pair")
    parser.add_argument("--theta", type=float, default=45., help="pointer mixing angle in degrees")
    parser.add_argument("--delta", type=float, default=.5, help="residual exponent in (24)")
    parser.add_argument("--shift", type=int, choices=sorted(SHIFTS), default=5,
                        help="exponent of 3 in the test shift")
    parser.add_argument("--s", type=int, help="one scale, 1 through 16384")
    o = parser.parse_args()
    phase = o.phase if o.phase is not None else (0 if o.mode == "pointer" else 180)
    if not (0 <= phase <= 360 and 0 <= o.theta <= 90):
        parser.error("Use phase in [0,360] and theta in [0,90]")
    if not (o.delta == 0 or .05 <= o.delta <= 1):
        parser.error("Use delta = 0 or .05 <= delta <= 1")
    if o.s is not None and not 1 <= o.s <= 16384:
        parser.error("Use 1 <= s <= 16384")
    if o.mode == "pointer":
        for k, val in pointer(o.theta, phase).items():
            print(f"{k:12s} {val:.9f}")
        return
    for i, s in enumerate([o.s] if o.s else SCALES):
        result = paired(s, phase) if o.mode == "pair" else overlap(s, o.delta, o.shift)
        if i == 0:
            print("     s", "".join(f"{key:>14s}" for key in result))
        print(f"{s:6d}", "".join(f"{x:14.9f}" for x in result.values()))
    if o.mode == "loss":
        print(f"Fully compensated limit {overlap_limit(0, o.shift):.9f}")


if __name__ == "__main__":
    main()
