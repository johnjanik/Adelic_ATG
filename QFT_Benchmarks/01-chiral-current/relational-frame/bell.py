"""Two-arm readout, finite-width frame measurements and the neutral code."""
from itertools import product
from math import cos, pi
import numpy as np
from tracker import log, mass, save, F
from witness import residues, mu

J = 8


def cosine(n):
    # Lower bound at pi/n using pi < 355/113 and the alternating series.
    t = (F(355, 113*n))**2
    return max(F(0), 1-t/2+t*t/24-t**3/720)


def weights(L=4):
    d = 2*L
    A, B = residues(True, d), residues(False, d)
    return [sum(A[(a-j) % d]*B[(b-j) % d] for j in range(d))
            for a, b in product(range(2), repeat=2)]


def frame_test(w):
    x = np.arange(w)
    f = np.sqrt(2/(w+1))*np.sin((x+1)*pi/(w+1))
    c = cos(pi/(w+1))
    assert np.isclose(f@f, 1) and np.isclose(f[:-1]@f[1:], c)
    # On the asymptotic branches at 2, two readouts per active side.
    for d in (-24, 24):
        def depths(t):
            return (max(0, -t-1), max(0, -t-2))+(max(0, t-3),)*2
        overlap = 1.
        for a, b in zip(depths(d), depths(d-1)):
            vals = np.arange(min(a, b)-w+1, max(a, b)+1)
            def amp(t):
                return np.where((0 <= t-vals) & (t-vals < w),
                                f[(t-vals) % w], 0)
            overlap *= amp(a)@amp(b)
        assert abs(overlap-c*c) < 1e-13


def povm():
    U = np.roll(np.eye(29), 1, axis=0)
    total = moment = 0
    for h in range(J):
        z = np.exp(2j*pi*h/J)
        A = sum(np.sqrt(2/J)*np.sin((l+1)*pi/J)*z**(-l)*np.linalg.matrix_power(U, l)
                for l in range(J-1))
        M = A.conj().T@A/J
        assert np.linalg.eigvalsh(M)[0] >= -1e-13
        total += M
        moment += z*M
    assert np.max(abs(total-np.eye(len(U)))) < 1e-13
    assert np.max(abs(moment-cos(pi/J)*U)) < 1e-13
    for x, y, d in product(range(8), range(8), range(-24, -16)):
        a, b = (x+d) % 2, (y+d) % 2
        j, k = (a-x-d)//2, (b-y-d)//2
        assert ((j-k) % 4 == 0) == ((a-x-b+y) % 8 == 0)
        if a == b == 0:
            assert ((-x-d-1+1)//2, (-y-d-1+1)//2) == (j, k)
    print('phase effects, first moment and 512 label checks passed')


def bounds():
    a, b, c, d = weights()
    assert a == d
    gap = F(1, 10**12)
    z = a-log(F(3, 2))**2*F(253, 2000)
    normal = a+b+c+d
    neutral = 2*(a*a+b*c)
    p = F(4, 9)*(mass(1, True)+mass(2, True))*(mass(1, False)+mass(2, False))
    z0 = 1-(log(F(3, 2))*log(3))**2/2
    print('residue weights lower', *[float(x) for x in (a, b, c, d)])
    print('real coherence factors lower', float(z), float(z0))
    print('acceptance lower: single, neutral, flagged neutral, two flagged links',
          *[float(x) for x in (normal/4, neutral/16, p**2/8, p**4/64)])
    assert normal/4 > F(3222, 10000) and neutral/16 > F(311, 10000)
    assert p**2/8 > F(19, 1000) and p**4/64 > F(36, 100000)
    rows = []
    for w in [1, 2, 3, 4, 5, 6, 7, 8, 11, 15, 31, 63, None]:
        if w:
            frame_test(w)
        eta = cosine(w+1)**2 if w else F(1)
        extra = (w-1)*log(2)+log(3) if w else ''
        one = (a+cosine(J)*eta*mu*z)/(normal+gap)
        two = (a*a+cosine(J)*(eta*mu*z)**2)/(neutral+gap)
        vis = cosine(J)*(mu*z0*eta)**2
        # rational lower square root of 4(1+vis^2)
        from math import isqrt
        chsh = F(isqrt(int(4*(1+vis**2)*10**24)), 10**12)
        ghz = (1+vis**2)/2
        rows.append([w or 'unread', extra, eta, one, two, vis, chsh, ghz])
    save('readout', 'width extra_log_error_hi overlap_lo bell_lo neutral_lo visibility_lo chsh_lo ghz_lo', rows)
    return rows


if __name__ == '__main__':
    povm()
    bounds()
