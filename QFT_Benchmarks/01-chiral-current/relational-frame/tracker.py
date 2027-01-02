"""Bounds for the denominator frame. Fractions throughout the certificates."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'valuation-flow'))
from spectrum import F, primitive, V, Z, LCM, DEPTH, SCALE, save


def log(x, side=1):
    return F(primitive(F(x), True)[side], SCALE)


def mass(j, psi, side=0):
    norm = Z if psi else V
    gap = primitive(F(j+1), psi)[side]-primitive(F(j), psi)[1-side]
    return F(gap, SCALE*LCM[j])/norm[1-side]


def moment(psi, k, side):
    def ant(j, bound):
        if psi:
            return log(j, bound)**(k+1)/(k+1)
        t = log(j, 1-bound)
        return -(t+1 if k == 1 else t*t+2*t+2)/j
    s = sum((ant(j+1, side)-ant(j, 1-side))/LCM[j] for j in range(1, DEPTH))
    # log(v) <= j on shell j. Integrand mass <= 1/j.
    return (s+side*F(4*(DEPTH+1), 2**DEPTH))/(Z if psi else V)[1-side]


def seed():
    rows = []
    bound = 0
    for psi in (True, False):
        m = [mass(j, psi) for j in range(1, DEPTH)]
        assert 0 <= 1-sum(m) < F(1, 10**14)
        # log L_j <= j log j <= j^2
        size = sum(mass(j, psi, 1)*log(LCM[j]) for j in range(1, DEPTH))
        size += F(4*(DEPTH+1), 2**DEPTH)/(Z if psi else V)[0]
        bound += (2 if psi else 1)*size
        rows.append(['psi' if psi else 'tau', size] +
                    [moment(psi, k, side) for k in (1, 2) for side in (0, 1)])
    save('seed', 'law log_lcm_hi k_lo k_hi k2_lo k2_hi', rows)
    spread = rows[0][-1]+rows[1][-1]-2*rows[0][2]*rows[1][2]
    assert spread < F(253, 1000)
    # E log(gcd) = E log(square divisor root) = sum_{p,k>=1} log(p)/p^(2k).
    # Use sum log(n)/n^2, exact prime powers up to N and integral beyond.
    N = 1000
    primes = [p for p in range(2, N+1) if all(p % i for i in range(2, p))]
    tail = (1+log(N))/N
    bound += 2*(sum(log(p)/(p*p-1) for p in primes)+tail)
    # P(g=1) and P(B=1), base 6/pi^2, upper pi by 355/113.
    def prob(j):
        z = 6/F(355, 113)**2
        for p in primes:
            if p > j:
                break
            z *= F(p, p+1)
        return z
    gcd = sum(mass(j, True)*mass(k, False)*prob(max(j, k))
              for j, k in product(range(1, DEPTH), repeat=2) if min(j, k) == 1)
    sq = sum(mass(j, True)*prob(j) for j in range(1, 4))
    print('seed log-ratio second moment upper', float(spread))
    print('tracking error upper, exact-event lower', float(bound), float(gcd*sq))
    assert bound < F(1934, 1000) and gcd*sq > F(2659, 10000)
    return bound, gcd*sq


def estimate(n):
    return max(0, -(n[2]//2))+min(0, n[0], n[1])


def checks():
    count = 0
    for x, y, z in product(range(10), repeat=3):
        for d in range(-17, 18):
            n = x+d, y+d, z-2*d
            lo, hi = -(n[2]//2), min(n[:2])
            e = estimate(n)
            assert lo == d-z//2 and hi == d+min(x, y)
            assert e == min(range(lo, hi+1), key=abs)
            assert abs(e-d) <= max(z//2, min(x, y))
            count += 1
    print(count, 'prime interval tests')


if __name__ == '__main__':
    checks()
    seed()
