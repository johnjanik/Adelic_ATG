"""Independent finite matrix tests of regional energies, signs and truncation."""
import numpy as np
from bounds import F, V, save, coupling
from tracker import log


def locality():
    # Absolute errors for an M-cycle, shortest signed distances, zero at ties.
    rows = []
    M = 64
    L = F('.023387')
    for n in (1024, 2048, 4096, 8192, 16384):
        a = sum(1 for i in range(1, 32) if 3**i <= n)
        b = sum(1 for i in range(1, 32) if 7**i <= n)
        r = a+b
        assert 2*r+1 < M/2
        d = 1/(V[0]**3*n**2)
        gradient = 2*d*(log(n)+F(1, 2))
        whole = 2*log(n)*L+gradient
        # First moment commutator B minus its finite range version.
        unfolded = 2*d*whole+2*L*gradient
        folded = 4*M*L*d
        line = F('.00004522')
        rows.append([n, r, d, gradient, unfolded, folded, line-unfolded-folded])
        if n == 4096:
            assert r == 11 and line-unfolded-folded > F('.000043')
            print('64-bin current lower, per-link lower', float(rows[-1][-1]),
                  float(rows[-1][-1]/64))
    save('range', 'cutoff radius mass_hi gradient_hi line_error_hi cyclic_error_hi lower', rows)


def check(M, sign3, sign7):
    # On a tail the position is linear, with sign3, sign7 fixed. Each mark
    # below has a genuine partner of opposite orientation.
    labels = [(3, 2, 1, 0), (4, 3, -1, 0), (9, 8, 2, 0), (7, 6, -1, 1),
              (7, 5, 0, 1), (5, 4, 0, 0)]
    t = np.arange(M)
    eye = np.eye(M)
    h = np.zeros_like(eye)
    H = np.zeros((M, M, M))
    # Smooth overlaps across each adjacent pair of bins.
    Fdiag = (eye+np.roll(eye, -1, axis=0))/2
    ds = []
    for a, b, k, l in labels:
        lam = float(coupling(F(a, b))[0])
        for eps in (-1, 1):
            step = eps*(-sign3*k+sign7*l)
            U = np.roll(eye, step, axis=0)
            D = eye-U
            h += lam*(eye-U)
            H += lam/2*(D.T@(Fdiag[:, :, None]*D))
            ds.append((step, lam))
    assert np.max(abs(H.sum(axis=0)-h)) < 1e-14
    assert np.min(np.linalg.eigvalsh(H)) > -1e-13
    J = 1j*(H[:, None]@H[None, :]-H[None, :]@H[:, None])
    assert np.max(abs(J+J.swapaxes(0, 1))) < 1e-14
    assert np.max(abs(J.sum(axis=1)+1j*(h@H-H@h))) < 1e-14
    # Eigenvector of shift by one with eigenvalue exp(i theta).
    theta = 2*np.pi*t/M
    U = np.exp(-1j*np.outer(t, theta))/np.sqrt(M)
    if M == 4:
        I = sum(J[j, (j+1) % M] for j in range(M))
        D = sum(-lam*np.sin(step*np.pi/2)*np.sin(step*theta) for step, lam in ds)
        S = sum(lam*(1+np.cos(step*np.pi/2))/2*(1-np.cos(step*theta))
                for step, lam in ds)
        expected = D*S/2
    else:
        dist = (t[None, :]-t[:, None]+M//2) % M-M//2
        dist[dist == -M//2] = 0
        I = np.einsum('ij,ijkl->kl', dist, J)/2
        grad = sum(-lam*step*np.sin(step*theta) for step, lam in ds)
        expected = grad*sum(lam*(1-np.cos(step*theta)) for step, lam in ds)
    assert np.max(abs(I@U-U*expected)) < 2e-14


def pointer():
    # Circular response and bounded errors including wraparound.
    M, w = 128, 15
    f = np.zeros(M)
    f[:w] = np.sqrt(2/(w+1))*np.sin(np.pi*(np.arange(w)+1)/(w+1))
    corr = np.array([f@np.roll(f, k) for k in range(M)])
    assert abs(corr[1]-np.cos(np.pi/(w+1))) < 1e-14
    assert np.max(abs(np.fft.fft(abs(np.fft.fft(f))**2/M)-corr)) < 1e-13
    for k in range(-257, 258):
        assert 1-corr[k % M] < k*k*(1-corr[1])+1e-12
    n = np.arange(-2*M, 2*M)
    for K in (10, 6, 5):
        for a in range(K):
            for b in range(2*K):
                diff = np.maximum(n-b//2, 0)-np.maximum(-n-a, 0)
                for shift in (1-w, 0, w-1):
                    assert np.max(abs((diff+shift-n+M//2) % M-M//2)) <= K+w-2


if __name__ == '__main__':
    for size in (4, 16):
        for u in (-1, 1):
            for v in (-1, 1):
                check(size, u, v)
    print('positive splits, continuity, four-region and signed distance identities passed')
    pointer()
    print('cyclic spectrum and tracking errors passed')
    locality()
