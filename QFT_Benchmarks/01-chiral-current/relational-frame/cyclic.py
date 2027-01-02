"""Finite labels for displacement modulo 128. No absolute outcome is retained."""
from itertools import product
import numpy as np
from tracker import F, Z

M, w = 128, 7


def circle(x):
    return abs((x+M//2) % M-M//2)


def certificate():
    # The two relevant initial coordinates have law psi, E j <= 2/Z.
    failure = 2/Z[0]*sum(F(1, p**k)+F(1, p**(2*k)) for p, k in [(2, 10), (3, 6)])
    assert failure < F(5, 1000)
    cases = 0
    for prime, K in ((2, 10), (3, 6)):
        for d, u, v in product(range(-2*M, 2*M), range(K), range(2*K)):
            front = max(0, -d-u)
            back = max(0, d-v//2)
            if prime == 2:
                for j in range(1-w, w):
                    assert circle((back-front+j) % M-d) <= 15
                    cases += 1
            else:
                assert circle((back-2*((front+1)//2)) % M-d) <= 5
                cases += 1
    print('cyclic labels:', cases, 'cases, simultaneous success above', float(1-failure))


def overlaps():
    f = np.zeros(M)
    f[:w] = np.sqrt(2/(w+1))*np.sin(np.pi*(np.arange(w)+1)/(w+1))
    assert np.isclose(f@f, 1) and np.isclose(f@np.roll(f, 1), np.cos(np.pi/(w+1)))
    for k in range(-2*M, 2*M+1):
        assert np.isclose(f@np.roll(f, k), f@np.roll(f, -k))
        for parity in (0, 1):
            d = -6*M+parity
            a, b = ((-d-i+1)//2 for i in (0, k))
            assert (a % M == b % M) == ((a-b) % M == 0)
            if k == 1:
                assert (a % M == b % M) == (parity == 0)
    print('cyclic overlaps, including wraparound, passed')


if __name__ == '__main__':
    certificate()
    overlaps()
