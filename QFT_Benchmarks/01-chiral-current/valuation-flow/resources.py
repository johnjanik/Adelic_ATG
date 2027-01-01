"""Finite checks of the neutral internal prime registers and entropy regulator."""
from math import log, log1p, prod, gcd
from fractions import Fraction as F
import numpy as np
from spectrum import save, nu


def plus(n):
    return n % 4 < 2


def flip(n):
    return n+1 if n % 2 else n-1


def budget(p, T):
    b = log1p(p**3/T)
    a = min(log(p), b)
    z = (1-1/p)*(1+1/np.expm1(a)+T/p**3)
    assert 1-1e-12 <= z <= 1+2*T/p**3+1e-12
    return a, b, z


def checks():
    # Check response and regulator simultaneously in signed valuation coordinates.
    for T in (1, 10, 50, 500):
        for p in (2, 3, 5, 7, 11, 31):
            a, b, _ = budget(p, T)
            def potential(n):
                return n*log(p)-a*max(n, 0)-b*max(-n, 0)
            for n in range(-40, 41):
                assert flip(flip(n)) == n and plus(flip(n)) != plus(n)
                for j in range(-7, 8):
                    u = sum(potential(n+d*j)-potential(n) for d in (1, 1, -2))
                    assert abs(u) <= 4*b*abs(j)+1e-12
    print('all signed shell and involution checks passed')


def transport():
    primes = [p for p in range(2, 600) if all(p % d for d in range(2, p))]
    rows = []
    for i, p in enumerate(primes):
        # Haar lattice. Error from n = 2,3 mod 4.
        wrong = F(1, p*p+1)
        assert wrong == (1-F(1, p))*(F(1, p**2)+F(1, p**3))/(1-F(1, p**4))
        # Normalized squarefree-conditioning event on the first i+1 primes.
        free = prod(1-F(1, q*q) for q in primes[:i+1])
        rows.append([i+1, p, wrong, float(free), 4*log(p)])
    save('registers', 'index prime lattice_error squarefree_mass unit_shift_height', rows)
    # Positions are 1-based prime indices. Test away from the distant endpoint.
    states = list(range(1, 101))
    for t in range(1, 25):
        for start in (0, 1):
            for i in range(start, 99, 2):
                states[i], states[i+1] = states[i+1], states[i]
        assert states[0] == 2*t
        assert states[0:2*t:2] == list(range(2*t, 0, -2))
        assert states[1:49:2] == list(range(2*t+2, 2*t+49, 2))
    # X interchanges the two eigenspaces. The orientation changes with the rotation.
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    for sign in (-1, 1):
        U = (np.eye(2)+sign*1j*X)/np.sqrt(2)
        assert abs((U.conj().T@Y@U)[0, 0]-sign) < 1e-14
    print('24 shifts with two swap layers and both port rotations passed')


if __name__ == '__main__':
    checks()
    transport()
