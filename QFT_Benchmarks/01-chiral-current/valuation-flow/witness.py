"""Exact shell intervals and the heralded three-arm limiting state."""
from fractions import Fraction as F
from itertools import product
from math import prod
import numpy as np
from spectrum import LCM, DEPTH, V, Z, primitive, SCALE, save

mu = F(545, 1000)
words = list(product((0, 1), repeat=3))


def residues(psi, d, halve=False):
    # After fixing the reciprocal shell j, y is Haar on L_j Zhat.
    norm = Z if psi else V
    p = [F(0)]*d
    for j in range(1, DEPTH):
        k = 0
        while 3**(k+1) <= j:
            k += 1
        gap = F(primitive(F(j+1), psi)[0]-primitive(F(j), psi)[1], SCALE)
        mass = gap / LCM[j] / norm[1]
        width = 2*d if halve else d
        for i in range(width):
            a = k+i
            b = (a//2 if halve else a) % d
            p[b] += mass * F(2, 3**(i+1))/(1-F(1, 3**width))
    # The omitted tail and interval errors are bounded by the missing mass.
    assert min(p) >= 0 and 0 <= 1-sum(p) < F(1, 10**14)
    return p


def weights(L):
    d = 2*L
    u, v, w = residues(True, d), residues(False, d), residues(True, d, True)
    W = [sum(u[(a-j) % d]*v[(b-j) % d]*w[(j-c) % d] for j in range(d))
         for a, b, c in words]
    assert W[0] == W[7]
    return W


def stats(W, f):
    # filter diag(1,f) on arms 1,2 and diag(f^2,1) on arm 3
    diag = [p*f**(2*(a+b+2*(1-c)))/4 for p, (a, b, c) in zip(W, words)]
    lo, hi = sum(diag), sum(diag)+F(1, 10**12)
    ghz = diag[0]*(1+mu)/hi
    mermin = 8*diag[0]*mu/hi
    return lo, hi, ghz, mermin, diag


def block(x, y, z, d):
    # x,y are initial valuations, z is half the third valuation rounded down.
    a, b, c = (x+d) % 2, (y+d) % 2, (d-z) % 2
    j = ((a-x-d)//2, (b-y-d)//2, (z-d+c)//2)
    return 4*a+2*b+c, j


def enumerate_events():
    count = 0
    for L in (1, 2, 3, 4, 5, 8):
        for x, y, z in product(range(2*L), repeat=3):
            for d in (-66, -65, -64, -63):
                word, j = block(x, y, z, d)
                a, b, c = words[word]
                assert min(j) >= 1
                match = len({i % L for i in j}) == 1
                modular = len({(a-x) % (2*L), (b-y) % (2*L), (z+c) % (2*L)}) == 1
                assert match == modular
                if word == 0:
                    assert block(x, y, z, d+1) == (7, j)
                count += 1
    print(count, 'local label tests')


def validate_density(diag, ghz, mermin):
    # rho[000,111]=+i mu diag[0], target (|000>-i|111>)/sqrt(2).
    state = np.diag(np.array(diag, complex))
    state[0, 7] = 1j*float(mu*diag[0])
    state[7, 0] = state[0, 7].conjugate()
    state /= np.trace(state)
    assert np.min(np.linalg.eigvalsh(state)) > -1e-15
    g = np.array([1]+[0]*6+[-1j])/np.sqrt(2)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    def triple(a, b, c):
        return np.kron(np.kron(a, b), c)
    M = triple(Y, Y, Y)-triple(Y, X, X)-triple(X, Y, X)-triple(X, X, Y)
    assert abs(g.conj()@state@g-float(ghz)) < 5e-9
    assert abs(np.trace(state@M)-float(mermin)) < 5e-9
    assert max(abs(a*b*c-a*e*f-d*b*f-d*e*c)
               for a, b, c, d, e, f in product((-1, 1), repeat=6)) == 2


def main():
    enumerate_events()
    rows = []
    for L in (1, 2, 3, 4, 5, 8):
        W = weights(L)
        for f in (F(1), F(2, 3), F(1, 2), F(2, 5), F(1, 3)):
            lo, hi, ghz, mermin, diag = stats(W, f)
            validate_density(diag, ghz, mermin)
            rows.append([L, f, lo, hi, ghz, mermin])
            if L == 4:
                if f == 1:
                    assert ghz > F(504, 1000) and lo > F(265, 1000)
                    save('weights', 'bits W_lower', [[format(j, '03b'), w] for j, w in enumerate(W)])
                if f == F(2, 5):
                    assert ghz > F(72, 100) and lo > F(475, 100000) and mermin > F(203, 100)
                print('four labels, f =', f, 'success bounds, fidelity, Mermin',
                      *[format(float(x), '.12g') for x in (lo, hi, ghz, mermin)])
    save('filters', 'labels f success_lo success_hi fidelity_floor mermin_floor', rows)
    print(len(rows), 'density and Mermin tests')


if __name__ == '__main__':
    main()
