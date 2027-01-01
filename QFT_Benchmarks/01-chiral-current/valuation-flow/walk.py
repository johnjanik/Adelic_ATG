"""Numerical finite-time diagnostic only. The limiting proof uses no quadrature."""
from math import gcd, lcm, log
from fractions import Fraction as F
import numpy as np
from scipy.stats import qmc
from scipy.special import jv
from spectrum import coupling, nu, r, save
from witness import words, weights

D = 8  # two words per label
M = 512
sampling = [50, 100, 140, 180, 210, 250, 300, 350, 400, 450, 500, 550,
            600, 650, 700, 750, 800, 900, 1000, 1250, 1500, 1750, 2000, 2500, 2960, 3290, 5000]


def one(psi):
    # Initial valuation distribution. Use the geometric tails through level 79.
    a = np.zeros(80)
    L = 1
    for j in range(1, 56):
        L = lcm(L, j)
        v = 0
        while 3**(v+1) <= j:
            v += 1
        mass = log(1+1/j) if psi else 1/j/(j+1)
        a[v:] += mass/L*(2/3)*3.**(-np.arange(len(a)-v))
    return a/a.sum()


def kernels():
    # Rows indexed by the negative shift d. Both incoming valuations must
    # be < -d to land on the negative side of the first two arms.
    a, b = one(True), one(False)
    c = a.reshape(-1, 2).sum(axis=1)
    z = [sum(c[j::D]) for j in range(D)]
    probs = np.zeros((8, M))
    x = np.zeros(D)
    y = np.zeros(D)
    for m in range(1, M//2+1):
        if m <= len(a):
            x[(m-1) % D] += a[m-1]
            y[(m-1) % D] += b[m-1]
        for i, (u, v, w) in enumerate(words):
            probs[i, -m] = sum(x[(u-j) % D]*y[(v-j) % D]*z[(j-w) % D]
                               for j in range(m % 2, D, 2))
    assert np.max(abs((probs[:, -100]+probs[:, -101])-np.array(weights(4), float))) < 5e-14
    return probs


def symbols(N, exponent, seed):
    primes = [p for p in range(2, N+1) if p != 3 and all(p % d for d in range(2, p))]
    angles = qmc.Sobol(len(primes), scramble=True, seed=seed).random_base2(exponent)*2*np.pi
    freq = {}
    # phi = theta_3 - theta_2. Conditional on the other angles, e^i phi
    # is exactly the step r. Frequency-zero terms cancel from both observables.
    for a in range(2, N+1):
        for b in range(1, a):
            k = nu(a)-nu(b)
            if not k or gcd(a, b) != 1:
                continue
            z = np.array([nu(a, p)-nu(b, p) for p in primes])
            z[0] += k
            lam = float(sum(coupling(F(a, b)))/2)
            freq[k] = freq.get(k, 0)+2*lam*np.exp(1j*(angles@z))
    h = np.zeros((2**exponent, M))
    v = np.zeros_like(h)
    phi = 2*np.pi*np.arange(M)/M
    for k, val in freq.items():
        f = val[:, None]*np.exp(1j*phi*k)
        h += f.real
        v -= k*f.imag
    return h, -np.mean(np.sign(v)*np.sin(phi))


def waves(h, s):
    a = np.fft.fft(np.exp(1j*s*h), axis=1)/M
    p = np.mean(abs(a)**2, axis=0)
    c = np.mean(a*np.roll(a.conj(), -1, axis=1), axis=0)
    assert abs(sum(p)-1) < 1e-13
    assert max(p[M//2-3:M//2+4]) < 1e-20
    assert np.max(abs(c)**2-p*np.roll(p, -1)) < 2e-14
    return p, c


def read(k, p, z, f):
    amp = np.array([f**(a+b+2*(1-c)) for a, b, c in words])
    d = (k@p)*amp**2
    e = (k[0]@z)*amp[0]*amp[7]
    assert abs(e)**2 <= d[0]*d[7]+1e-16
    P = sum(d)
    return [P, (.5*(d[0]+d[7])+e.imag)/P, 8*e.imag/P]


def main():
    K = kernels()
    phi = 2*np.pi*np.arange(M)/M
    for s in (.5, 3., 28.):
        p, z = waves(np.cos(phi)[None, :], s)
        a = jv(np.fft.fftfreq(M)*M, s)
        assert np.max(abs(p-a*a)) < 5e-15
        assert np.max(abs(z+1j*a*np.roll(a, -1))) < 5e-15
    data, cross, hist = [], [], []
    for N, power, seed in [(16, 9, 102), (32, 10, 107), (48, 11, 110)]:
        h, alignment = symbols(N, power, seed)
        print('diagnostic cutoff, samples, alignment', N, len(h), format(alignment, '.7g'))
        for s in (sampling if N == 48 else [140, 500, 1000, 2960, 5000]):
            p, z = waves(h, s)
            vals = [*read(K, p, z, 1.), *read(K, p, z, .4)]
            if s in (140, 500, 1000, 2960, 5000):
                cross.append([N, len(h), s, *vals])
                if N == 48:
                    print(s, *[format(x, '.8g') for x in vals])
            if N == 48:
                data.append([s, *vals])
                if s in (140, 1000, 2960):
                    hist.append(p)
    names = 's accept fidelity mermin filtered_accept filtered_fidelity filtered_mermin'
    save('finite', names, data)
    save('comparison', 'cutoff samples '+names, cross)
    save('distribution', 'step s140 s1000 s2960',
         [[i, *[p[i] for p in hist]] for i in range(-75, 76)])
    print('single-mark Fourier and finite-time density checks passed')


if __name__ == '__main__':
    main()
