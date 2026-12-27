"""Finite identities behind Note 37. Run with Python 3.10+ and NumPy."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod

import numpy as np
from numpy.testing import assert_allclose

from symmetry import centers, counts, level, packet_bounds, shell_action


def check_group():
    # Fourier acts as a quarter turn on each phase plane. R negates only
    # the real phase plane. Test which actions preserve positive position.
    rotation = np.array([[0, -1], [1, 0]])
    choices = list(product(range(4), range(2)))
    images = set()
    for a, b in choices:
        finite = np.linalg.matrix_power(rotation, a)
        real = (-1)**b * finite
        images.add((tuple(real.flat), tuple(finite.flat)))
        expected = int(finite[0, 0]) if real[0, 0] == 1 else None
        assert shell_action(a, b) == expected
    assert len(images) == 8
    for s in (1, 2, 3, 4):
        total, kept, fixed = counts(s)
        assert total == len(images)**s * len(list(permutations(range(s))))
        tags, unpermuted = set(), 0
        for order in permutations(range(s)):
            for sign in product((1, -1), repeat=s):
                columns = tuple((i+1)*sign[i] for i in order)
                tags.add(columns)
                unpermuted += tuple(map(abs, columns)) == tuple(range(1, s+1))
                assert sum(k*k for k in columns) == sum((i+1)**2 for i in range(s))
                for p in (2, 3, 5):
                    # Sample residues under all scalar dilations modulo p.
                    v = tuple((2*i+1) % p for i in range(s))

                    def apply(w):
                        return tuple(sign[i]*w[i] % p for i in order)

                    assert any(v) == any(apply(v))
                    for q in range(p):
                        assert apply(tuple(q*x for x in v)) == tuple(q*x % p for x in apply(v))
        assert (len(tags), unpermuted) == (kept, fixed)
    assert counts(2) == (128, 8, 4)
    print("Projective groups, shell actions and finite residue examples passed.")


def check_energies():
    for s, i, extra in product((1, 2, 4, 31), range(1, 41), (0, 1, 5, 12)):
        n = i + extra
        value = level(i, n, s)
        assert value == 65536 * (F((4096*i*n+1)**2, i*i)+(s-1)*4097**2)
        assert value.denominator == F(65536, i*i).denominator
        if i == 3:
            assert value.denominator == 9
    assert level(3, 5, 2) == F(257298606456832, 9)
    assert level(1, 1, 1) == (2**19-1+524545)**2  # m = 524545^2
    assert level(512, 512, 1).denominator == 4
    print("Exact scaled energies and reduced denominators passed.")


def check_labels():
    # Independent enumeration of prime, denominator and bit subsets.
    for h in (1, 2, 3, 4, 6, 8, 12, 30, 60, 105, 144):
        primes = [p for p in range(2, h+1) if h % p == 0
                  and all(p % k for k in range(2, p))]
        expected = set()
        for p, b in product(primes, range(1, h+1)):
            if F(p*(2 if p == 2 else 1), b).numerator != 1:
                continue
            for k in range(len(primes)+1):
                for bits in combinations(primes, k):
                    den = b*prod(l for l in bits if l != p)
                    if h % den == 0:
                        expected.add((p, b, bits, den))
        got = list(centers(h))
        assert len(got) == len(expected) and set(got) == expected
    assert len(list(centers(12))) == 16
    print("Ground labels in 11 compact windows passed.")


def close(x, y):
    assert_allclose(x, y, rtol=1e-10, atol=2e-12)


def check_heat():
    # A finite diagonal resolution and a noncommuting cyclic translation.
    m = 7
    identity = np.eye(m)
    shift = np.roll(identity, 1, axis=0)
    zero = np.zeros_like(identity)
    Y = np.block([[identity, zero], [zero, shift.T]])
    h = 3 + np.sqrt(np.arange(1, m+1))/12288
    for c in (2/3, 1.5):
        K = Y@(np.kron(np.eye(2), np.diag(h))
               + c*np.kron(np.ones((2, 2)), identity))@Y.T
        energies, basis = np.linalg.eigh(K@K)
        for t in (.0001, .02, .1):
            heat = (basis*np.exp(-t*energies))@basis.T
            low, high = np.exp(-t*h*h), np.exp(-t*(h+2*c)**2)
            a, b = np.diag((high+low)/2), np.diag((high-low)/2)
            close(heat, np.block([[a, b@shift], [shift.T@b, shift.T@a@shift]]))
            # Slice with bra f and ket S* f in spin-major order.
            f = identity[:, 2]
            row = np.kron(np.eye(2), f)
            col = np.kron(np.eye(2), shift.T@f)
            close(row@heat@col.T, [[0, b[2, 2]], [0, 0]])
            close(col@heat@row.T, [[0, 0], [b[2, 2], 0]])
            spectator = np.array([[.6, .1], [.1, .3]])
            for entry, polar in [(-heat[:m, m:], shift), (-heat[m:, :m], shift.T)]:
                left, values, right = np.linalg.svd(np.kron(entry, spectator))
                assert values.min() > 0
                close(left@right, np.kron(polar, np.eye(2)))
    print("Heat identities, spin slices and polar factors with spectators passed.")


def check_packet():
    # Coordinates and frequencies on (1/2) Z_2 / 2 Z_2.
    ix = np.arange(4)
    fourier = (1j)**np.outer(ix, ix)/2
    even = np.diag((ix % 2 == 0).astype(float))
    avg = (np.eye(4)+np.roll(np.eye(4), 2, axis=0))/2
    Q = (np.eye(4)-even)@(np.eye(4)-avg)
    line = np.array([0, 1, 0, -1])/np.sqrt(2)
    close(Q, np.outer(line, line))
    close(fourier@Q, Q@fourier)
    swap = np.array([[0, 1], [1, 0]])
    exchange = np.eye(8)+np.kron(swap-np.eye(2), Q)
    integral = np.kron(np.eye(2), even)
    close(exchange@integral, integral)
    close(exchange.T@exchange, np.eye(8))
    before = np.kron([1, 0], line)
    after = exchange@before
    close(after, np.kron([0, 1], line))
    clock = np.kron(np.diag([1, 0]), np.eye(4))
    close(clock@before, before)
    close(clock@after, np.zeros(8))
    lo, hi, c = packet_bounds(False)
    assert c*c == lo < hi == F(97, 256) < (2*c)**2
    lo, hi, c = packet_bounds(True)
    assert (2*c)**2 == lo < hi == F(305, 256)
    print("Local Fourier projection, conditional exchange and both band tests passed.")


if __name__ == "__main__":
    check_group()
    check_energies()
    check_labels()
    check_heat()
    check_packet()
