"""Independent finite tests for Adelic ATG 36. Run without -O."""
from fractions import Fraction as F
from itertools import product
from math import isclose, log, log2, pi

import numpy as np

import conditioning as f


def grid():
    # Orthogonal indicator basis on (Z/16Z)^2. All matrices below use
    # a common prefactor 16, except diagonal position masks and identity.
    pts = np.array(list(product(range(16), repeat=2)), dtype=np.int64)
    n = len(pts)
    identity = np.eye(n, dtype=np.int64)
    P = [np.all(pts % 2**(2-j) == 0, axis=1) for j in range(3)]
    diff = pts[:, None, :] - pts[None, :, :]
    D = [np.all(diff % 2**(2+j) == 0, axis=2)*4**j for j in range(3)]
    Q = (P[1] & ~P[0])[:, None]*(D[2]-D[1])
    B = (~P[1])[:, None]*(D[1]-D[0])
    H = (P[1] & ~P[0])[:, None]*(D[1]-D[0])
    for proj, rank in [(Q, 36), (B, 36), (H, 9)]:
        assert np.array_equal(proj, proj.T)
        assert np.array_equal(proj@proj, 16*proj)
        assert proj.trace() == rank*16

    def indices(p):
        return (p % 16) @ np.array([16, 1])

    assert not np.any(Q % 2)
    R = Q[indices(2*pts)]//2
    assert np.array_equal(R.T@R, 16*Q)
    assert np.array_equal(R@R.T, 16*B)
    V = 16*identity-Q-B+R+R.T
    assert np.array_equal(V, V.T)
    assert np.array_equal(V@V, 256*identity)
    assert np.any(abs(V) == 1)
    assert np.array_equal(V[P[0]], 16*identity[P[0]])
    for j in range(3):
        cut = P[j][:, None]*D[j]
        assert np.array_equal(V@cut, cut@V)
        assert np.array_equal(H@cut, cut@H)

    # Coefficients of z^0,...,z^7 for z=exp(2 pi i/16), reducing z^8=-1.
    powers = (pts@pts.T) % 16
    for j in range(8):
        C = (powers == j).astype(np.int64) - (powers == j+8)
        assert np.array_equal(C@V, V@C)
        assert np.array_equal(C@Q, B@C)
        assert np.array_equal(C@H, H@C)
    # Swap, shear, unit scalings by -1 and 3 generate GL_2(Z/16).
    for A in [[[0, 1], [1, 0]], [[1, 1], [0, 1]], [[-1, 0], [0, 1]], [[3, 0], [0, 1]]]:
        g = indices(pts @ np.array(A).T)
        assert len(set(g)) == n
        for mat in [V, H]:
            assert np.array_equal(mat[np.ix_(g, g)], mat)
    print("256 cells. Exact integer checks for the involution, Fourier, frames and cuts passed.")

    # Log height in [0, ln 2) at real radius in (1/2,1) selects exactly
    # the first sphere when the odd places are primitive.
    inside = P[1] & ~P[0]
    A = V[inside].T@V[inside]/256
    assert np.array_equal(A, np.diag(inside.astype(float)) + (B-Q)/16)
    assert np.array_equal(A@A, A)
    cells = indices(np.array([[2, 0], [2, 8], [10, 0], [10, 8]]))
    plus = np.zeros(n)
    plus[cells] = .5
    minus = plus.copy()
    minus[cells[2:]] *= -1
    assert np.array_equal(plus**2, minus**2)
    assert np.array_equal(V@plus, 16*plus)
    assert np.array_equal(Q@minus, 16*minus)
    assert not np.any((V@minus)[P[1]])
    # The other two examples use a coarser packet in the same sphere.
    coset = np.all((pts-[2, 0]) % 4 == 0, axis=1)
    constant = coset.astype(np.int64)
    alternating = constant*(1-2*((pts[:, 0]//4) % 2))
    assert not np.any(H@constant)
    assert np.array_equal(H@alternating, 16*alternating)

    u, v = (plus+minus)/np.sqrt(2), (plus-minus)/np.sqrt(2)
    assert not np.any(u*v)
    for ref in [0., .25, .5, 1.]:
        L = (1+.5*ref)*identity+.5*A
        eig, basis = np.linalg.eigh(L)
        witness = abs((u@basis * eig**(1j*pi/log(2))) @ (basis.T@v))
        for angle in [0, 19, 60, 90, 133, 180]:
            state = (u+np.exp(1j*pi*angle/180)*v)/np.sqrt(2)
            true = np.linalg.norm((V@state)[inside]/16)**2
            p, paired, pred = f.packet(angle, ref)
            assert abs(true-p) < 1e-12
            assert abs((true+ref)/2-paired) < 1e-12
            assert abs(witness-pred) < 1e-12 and witness > .60
    print("Verified the packet laws and tilted modular matrix element for four references.")


def bands():
    # Intersect the actual intervals in the radius before taking logarithms.
    sizes = [F(1, 7), F(1, 4), F(1, 2), F(1), F(15, 14), F(3, 2), F(3), F(5)]
    for c, d in product(sizes, repeat=2):
        a, b = max(c, d), min(2*c, 2*d)
        intersection = log2(b/a) if a < b else 0
        assert abs(f.leakage(c, d) - (1-intersection)) < 1e-13
        assert isclose(f.leakage(c, d), f.leakage(12*c, 12*d))
    assert 0 < f.leakage(10**20, 10**20+1) < 2e-20
    # Model disjoint sign chambers as bit strings with xor multiplication.
    for s in (2, 3):
        count = 2**s
        for subset in range(1, 2**count):
            source = {j for j in range(count) if subset >> j & 1}
            group = {h for h in range(count) if {j ^ h for j in source} == source}
            for h in range(count):
                for c, d in [(1, 1), (1, 2), (3, 4), (4, 3)]:
                    fits = all((j ^ h) in source and c >= d and 2*c <= 2*d for j in source)
                    assert fits == (h in group and c == d)
    print("Verified band leakage and all nonempty chamber sets in two and three fields.")


def arrows():
    for m in [2, 4, 8, 16, 32]:
        inputs = list(product(range(m), repeat=2))
        images = [f.phi(v, m) for v in inputs]
        assert len(set(images)) == m*m
        for v, out in zip(inputs, images):
            assert f.phi(out, m) == v
            if m > 2:
                assert tuple(i % (m//2) for i in out) == f.phi(v, m//2)
            for t in range(m):
                assert f.phi([t*i for i in v], m) == tuple(t*i % m for i in out)
        assert f.arrow(m) == (1, m-1)
    # The compressed Fourier matrix cannot be corrected by a column phase.
    vs = np.array(list(product(range(4), repeat=2)))
    perm = np.array([f.phi(x, 4) for x in vs])
    delta = (perm@perm.T-vs@vs.T) % 4
    assert np.all(delta[0] == 0) and np.any(delta != 0)
    print("Checked reduction, bijection, involution and homogeneity through modulus 32.")
    print("The Fourier pairing modulo four changes from 1 to 3 with the zero row fixed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep the checks active.")
    grid()
    bands()
    arrows()
