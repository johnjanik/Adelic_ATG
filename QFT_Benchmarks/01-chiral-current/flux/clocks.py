"""Tests for finite time modular stability, hidden positions and tail recovery."""
from math import log, cosh, prod
import numpy as np
from scipy.integrate import quad
from scipy.linalg import norm, expm
from crossings import save, V, c, F0, intervals


def primes(n):
    a = bytearray(b'\1')*(n+1)
    a[:2] = b'\0\0'
    for p in range(2, int(n**.5)+1):
        if a[p]:
            a[p*p::p] = b'\0'*len(a[p*p::p])
    return [p for p in range(2, n+1) if a[p]]


def characters(n):
    # Pick a nonempty product of independent unit signs killing primes up to n.
    marks = primes(n)
    extras = primes(1000)[len(marks):2*len(marks)+1]
    basis = {}
    for i, ell in enumerate(extras):
        v = sum((pow(p, (ell-1)//2, ell) != 1) << k for k, p in enumerate(marks))
        subset = 1 << i
        while v:
            key = v.bit_length()
            if key not in basis:
                basis[key] = v, subset
                break
            x, y = basis[key]
            v ^= x
            subset ^= y
        if not v:
            used = [p for j, p in enumerate(extras) if (subset >> j) & 1]
            for a in range(1, n+1):
                assert prod(1 if pow(a, (p-1)//2, p) == 1 else -1 for p in used) == 1
            assert used
            return used
    raise AssertionError('missing dependence')


def verify():
    rng = np.random.default_rng(110)
    for n in [2, 3, 4, 6, 9]:
        for _ in range(6):
            z = rng.uniform(-4, 4, n)
            p = np.exp(z)/sum(np.exp(z))
            h = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
            h = (h+h.conj().T)/2
            diff = z[:, None]-z[None, :]
            w = abs(h)**2*p[None, :]
            def integrand(t):
                return np.sum(w*abs(np.exp(1j*t*diff)-1)**2)/cosh(np.pi*t)
            integral = 2*quad(integrand, 0, 18, epsabs=1e-12, epsrel=1e-12)[0]
            comm = h@np.diag(np.sqrt(p))-np.diag(np.sqrt(p))@h
            assert abs(norm(comm)**2-integral) < 1e-10
            for s in [.01, .06, .2]:
                u = expm(1j*s*h)
                tv = norm((u*p)@u.conj().T-np.diag(p), 'nuc')/2
                assert tv <= abs(s)*norm(comm)+1e-13
    print('30 modular identities and 90 trace distances checked')


def band(P, H, ps):
    # Lower bound on the loss from the common no-arrow projection.
    miss = prod(1-1/p for p in ps if P <= p <= H)
    tau = sum((np.exp(-x)-np.exp(-y))/L for x, y, L in intervals[:P-1])/V
    Z = sum((y-x)/L for x, y, L in intervals)
    psi = sum((y-x)/L for x, y, L in intervals[:P-1])/Z
    k1 = sum(((x+1)*np.exp(-x)-(y+1)*np.exp(-y))/L for x, y, L in intervals[:P-1])/V
    deficit = miss*(tau*(c+log(psi/tau))-k1)
    assert 0 < deficit <= F0+1e-14
    return P, H, miss, 1-deficit/F0


if __name__ == '__main__':
    verify()
    for n in [3, 10, 30, 100]:
        print('height', n, 'invisible sign at', *characters(n))
    ps = primes(2**20)
    vals = [band(p, p**m, ps) for p in [5, 11, 23, 47, 101] for m in [1, 2, 3]]
    save('tail', 'P H no_prime upper_fraction', vals)
    for row in vals[-3:]:
        print('prime band, no divisor, upper fraction', *row)
