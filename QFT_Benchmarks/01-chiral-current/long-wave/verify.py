"""Numerical regression tests. The continuum proofs do not use these matrices."""
from cone import F, coupling, nu, integral, gcd, save
import numpy as np


def cycle(M=48):
    x = np.arange(M)
    I = np.eye(M)
    h, d = np.zeros_like(I), []
    A, A4 = 0, 0
    # Linear patch Q=N_3-N_7. Both orientations appear in d.
    for a, b in ((3, 2), (7, 6), (9, 8), (49, 48), (7, 3), (4, 3)):
        k = nu(a)-nu(b)-nu(a, 7)+nu(b, 7)
        lam = float(coupling(F(a, b))[0])
        A += lam*k*k
        A4 += lam*k**4
        for j in (k, -k):
            D = I-np.roll(I, j, axis=0)
            h += lam*D
            d.append(np.sqrt(lam/2)*D)
    d = np.vstack(d)
    f = np.diag(.5+.45*np.cos(2*np.pi*x/M))
    g = np.kron(np.eye(len(d)//M), f)
    assert np.linalg.norm(d.T@d-h) < 1e-14
    assert np.linalg.eigvalsh(d.T@g@d)[0] > -1e-13
    # Energy continuity for the positive vertex terms.
    H = np.stack([d[i::M].T@d[i::M] for i in x])
    assert np.linalg.norm(H.sum(axis=0)-h) < 1e-14
    for a in (0, 11, M-1):
        assert np.linalg.norm(sum(H[a]@B-B@H[a] for B in H)+h@H[a]-H[a]@h) < 1e-14
    # Ordered two-time test in the Fourier basis. V = -h'.
    th = 2*np.pi*x/M
    Z = np.diag(np.exp(1j*th))
    L = M/(2*np.pi)
    U = np.exp(1j*np.outer(x, th))/np.sqrt(M)
    energy = (U@h@U.conj().T).diagonal().real
    assert np.max(abs(U@Z@U.conj().T-np.roll(I, -1, axis=0))) < 3e-14
    s = 2.1*L
    E = U.conj().T@np.diag(np.exp(1j*s*energy))@U
    word = U@E@Z@E.conj().T@Z.conj().T@U.conj().T
    target = np.exp(1j*s*(energy-np.roll(energy, -1)))
    assert np.max(abs(word-np.diag(target))) < 1e-13
    print('vertex energy, continuity and ordered phase checks passed')


def chain():
    # d is rectangular. Use the same d and position test on both halves.
    d = np.array([[1., -1.], [2., -2.], [-1., 1.]])
    f = np.diag([.25, .75])
    edge = np.diag([.25, .75, .25])
    pos = np.diag(np.r_[f.diagonal(), edge.diagonal(), edge.diagonal(), f.diagonal()])
    grading = np.diag([1, 1, -1, -1, -1, 1, 1, 1, -1, -1])
    comm = None
    for m in (0., .25, 2.):
        B = np.zeros((10, 10))
        B[2:5, :2] = d
        B[5:8, 2:5] = m*np.eye(3)
        B[8:, 5:8] = d.T
        B += B.T
        assert np.allclose(grading@B+B@grading, 0)
        assert np.allclose((B@pos@B)[:2, :2], d.T@edge@d)
        assert np.allclose((B@B)[:2, :2], d.T@d)
        if comm is None:
            comm = B@pos-pos@B
        assert np.allclose(comm, B@pos-pos@B)
        high = (np.sqrt(m*m+48)+m)/2
        positive = np.array([high, high-m, m, m, 0])
        assert np.allclose(np.linalg.eigvalsh(B), np.sort(np.r_[positive, -positive]))
    print('graded extensions: equal compression and commutators, unequal dispersions')


def fronts(N=64, M=32):
    # Directional supports sampled with other angles fixed to zero.
    # This plot is illustrative and independent of the directed tests.
    D = np.zeros((2, M, M, M, M))
    A = np.zeros((2, 2))
    vec = [None]+[np.array([nu(i, p) for p in [2, 3, 5, 7]]) for i in range(1, N+1)]
    for a in range(2, N+1):
        for b in range(1, a):
            if gcd(a, b) > 1:
                continue
            k = vec[a]-vec[b]
            n = k[[1, 3]]
            if not np.any(n):
                continue
            lam = float(coupling(F(a, b))[0])
            D[(slice(None), *tuple(k % M))] += 2*lam*n
            A += lam*np.outer(n, n)
        integral.cache_clear()
    from scipy.spatial import ConvexHull
    vel = np.vstack([np.fft.fftn(d).imag.ravel() for d in D]).T
    hull = vel[ConvexHull(vel).vertices]
    # Normalize orientation and thin the coordinate output to plot precision.
    hull = np.roll(hull, -np.argmax(hull[:, 0]), axis=0)
    ang = np.arange(120)*np.pi/60
    ellipse = np.array([np.cos(ang), np.sin(ang)]).T@np.linalg.cholesky(A).T
    save('outline', 'V3 V7', np.round(hull, 11).tolist())
    save('tangent', 'V3 V7', np.round(ellipse, 11).tolist())
    print('illustrative four-angle grid and quadratic projection computed')


if __name__ == '__main__':
    cycle()
    chain()
    fronts()
