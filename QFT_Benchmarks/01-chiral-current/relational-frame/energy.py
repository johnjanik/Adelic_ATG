"""All-mark energy scale and a finite graph check of the local continuity law."""
from math import gcd
import numpy as np
from tracker import F, V, save
from spectrum import coupling, integral, round_up


def scale(N=64):
    rows = []
    lo = hi = 0
    for a in range(2, N+1):
        for b in range(1, a):
            if gcd(a, b) == 1:
                low, high = coupling(F(a, b))
                lo -= round_up(-2*low)
                hi += round_up(2*high)
        integral.cache_clear()
        if a in (3, 4, 8, 16, 32, N):
            rows.append([a, lo, hi, hi+1/(a**2*V[0]**3)])
    save('scale', 'cutoff partial_lo partial_hi total_hi', rows)
    assert lo > F(22269, 10**6) and rows[-1][-1] < F(23387, 10**6)
    print('total graph energy on the seed between', float(lo), float(rows[-1][-1]))


def current():
    # Periodic two-prime grid with a local product phase removed.
    n = 9
    I = np.eye(n*n)
    H = np.zeros_like(I)
    edges = []
    for a, b, dx, dy in [(3, 2, -1, 1), (2, 1, 1, 0), (3, 1, 0, 1), (4, 3, 2, -1)]:
        weight = float(coupling(F(a, b))[0])
        for sign in (1, -1):
            move = np.roll(np.arange(n*n).reshape((n, n)), (sign*dx, sign*dy), (0, 1)).ravel()
            H += weight*(I-I[move])
            edges.append((move, weight))
    eig, vec = np.linalg.eigh(H)
    assert abs(eig[0]) < 1e-14 and eig[1] > 0
    for t in (0, 17, 120, 510):
        u = vec@(np.exp(-1j*eig*t)*vec[0])
        dot = -1j*H@u
        density = derivative = flow = 0
        for move, weight in edges:
            dif = u-u[move]
            density += weight/2*abs(dif)**2
            derivative += weight*(dif.conj()*(dot-dot[move])).real
            flow += weight*(dif.conj()*(dot+dot[move])).real
        assert np.min(density) >= 0
        assert abs(sum(density)-H[0, 0]) < 1e-14
        assert abs(sum(flow)) < 1e-14 and max(abs(derivative+flow)) < 1e-14
    print('positive vertex density and current balance passed on 81 sites')


if __name__ == '__main__':
    current()
    scale()
