"""Directed bounds on the sharp pulse cone and the quadratic germ at 3,7."""
from pathlib import Path
import sys
from math import gcd, isqrt
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'regional-current'))
from bounds import F, V, coupling, nu, integral, round_up, sqrt_hi, save
from tracker import log

N = 192
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
# Phases in units of pi/8. All remaining prime angles are zero.
WITNESS = {
    (1, 0): (0, 12, 15, 15, 14, 15, 14, 14, 13, 12),
    (0, 1): (0, 0, 0, 12, 0, 0, 0, 0, 0, 0),
    (1, 1): (0, 12, 15, 12, 14, 15, 14, 13, 13, 13),
    (1, -1): (0, 12, 15, 0, 14, 14, 13, 13, 13, 12),
    (1, 10): (15, 12, 13, 8, 12, 11, 11, 10, 9, 9),
    (1, -10): (15, 12, 13, 0, 12, 11, 11, 10, 10, 10)
}


def root_lo(x):
    return F(isqrt(int(x*10**24)), 10**12)


def trig():
    # sqrt(2 +/- sqrt(2))/2 and sqrt(2)/2, rounded outward.
    s = [F(0), root_lo(2-sqrt_hi(2))/2, root_lo(2)/2, root_lo(2+root_lo(2))/2, F(1)]
    a = s + s[-2:0:-1]
    return a + [-z for z in a]


def tail(p, order, n):
    # One representative a>b per inverse pair. Count multiples of p^j on
    # either side and bound (a,b) with a>n, ignoring coprimality.
    m = 0
    while p**(m+1) <= n:
        m += 1
    total = F(1, p-1) if order == 1 else F(p+1, (p-1)**2)
    x = F(1, p**3)
    z = x**(m+1)/(1-x)
    if order == 2:
        z *= 2*m+1+2*x/(1-x)
    return (total/n**2 + F(m**order, n**3) + F(5, 4)*z)/V[0]**3


def report(n, data, mixed):
    t3, t7 = [tail(p, 1, n) for p in (3, 7)]
    u3, u7 = [tail(p, 2, n) for p in (3, 7)]
    rows = []
    for (x, y), (test, cap, low, high) in data.items():
        first = 2*(abs(x)*t3+abs(y)*t7)
        second = (abs(x)*sqrt_hi(u3)+abs(y)*sqrt_hi(u7))**2
        rows.append([x, y, test-first, cap+first, low, high+second,
                     root_lo(low), sqrt_hi(high+second)])
    a, b, plus, minus, c, d = rows
    ratio = (c[2]**2+d[2]**2)/(2*(a[3]**2+100*b[3]**2))
    u = sqrt_hi(u3*u7)
    return rows, [n, ratio, mixed[0]-u, mixed[1]+u, max(plus[2], minus[2]),
                  max(plus[3], minus[3])]


def main():
    sine = trig()
    vec = [None]+[tuple(nu(i, p) for p in PRIMES) for i in range(1, N+1)]
    data = {w: [F(0)]*4 for w in WITNESS}
    mixed = [0, 0]
    convergence = []
    # Witness sums use lower coefficients plus a conservative absolute error.
    for a in range(2, N+1):
        for b in range(1, a):
            if gcd(a, b) != 1:
                continue
            k, l = vec[a][1]-vec[b][1], vec[a][3]-vec[b][3]
            if not (k or l):
                continue
            f, g = coupling(F(a, b))
            lo, hi = -round_up(-f), round_up(g)
            mixed[0] += k*l*(lo if k*l >= 0 else hi)
            mixed[1] += k*l*(hi if k*l >= 0 else lo)
            for (x, y), w in WITNESS.items():
                v = k*x+l*y
                if v == 0:
                    continue
                j = sum((r-s)*t for r, s, t in zip(vec[a], vec[b], w)) % 16
                # Every trig entry has error below 2e-12.
                err = (hi-lo)+2*hi/F(10**12)
                z = data[(x, y)]
                z[0] -= 2*(v*lo*sine[j]+abs(v)*err)
                z[1] += 2*abs(v)*hi
                z[2] += v*v*lo
                z[3] += v*v*hi
        integral.cache_clear()
        if a in (32, 64, 96, 128, N):
            rows, cert = report(a, data, mixed)
            convergence.append(cert)
    save('cone', 'x y speed_lo speed_hi quadratic_lo quadratic_hi wave_lo wave_hi', rows)
    save('separation', 'N ratio_lo A37_lo A37_hi Qspeed_lo Qspeed_hi', convergence)
    print('parallelogram ratio above', float(cert[1]))
    print('sharp Q speed between', float(cert[4]), float(cert[5]))
    print('off-diagonal A37 between', float(cert[2]), float(cert[3]))
    assert cert[1] > F('1.198') and cert[3] < F('-.000474')
    assert cert[4] > F('.01804') and cert[5] < F('.02066')
    assert max(r[5] for r in rows[2:4]) < F('.012528')


if __name__ == '__main__':
    main()
