"""Adelic ATG. Reproduce the stress and spin tests with Python 3.10+."""
import argparse
import csv
from math import gcd, lcm, log1p, pi, sqrt
import numpy as np
from numpy.testing import assert_allclose
from scipy.special import j0, roots_legendre


def check(x, y, tol=2.e-11):
    assert_allclose(x, y, rtol=tol, atol=tol)


def save(name, labels, rows):
    with open(name + '.csv', 'w', newline='') as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(labels.split())
        out.writerows(rows)


def grid(n, end=1.):
    t, w = roots_legendre(n)
    return (1 + t) * (end / 2), w * (end / 2)


def stress():
    # Smearing with exp(-v^2/2). Integrate the original two-packet norm.
    k, w = grid(120, 12)
    kernel = np.outer(k, k) * (2*pi)*np.exp(-(k[:, None]+k)**2)
    c = (w @ kernel @ w)/(8*pi*pi)
    check(c, 1/(48*pi))
    rows = []
    for d in [1, 2, 3, 4, 6, 8, 12, 16, 32, 64, 128, 256]:
        n = sum(gcd(x, y, d) == 1 for x in range(d) for y in range(d))
        formula = d*d
        for p in (2, 3):
            if d % p == 0:
                formula = formula//(p*p)*(p*p-1)
        check(n, formula, 0)
        rows.append([d, n, n*c, sqrt(n*c), c/n])
    save('stress', 'modulus modes variance norm variance_after_dividing_by_N', rows)
    print(f'Pair norm squared per channel {c:.12f}')
    print(f'Modulus 256 has {n} modes and variance {n*c:.8f}')


def rate(p):
    a = []
    m = 1
    for j in range(1, 201):
        m = lcm(m, j)
        a.append(log1p(1/j)/m)
    return sum(a[p-1:])/sum(a)


def graph():
    # Actual primitive valuation masses. Group tails at -12 and 12.
    rows = []
    for p in [2, 3, 5, 7, 11]:
        levels = np.arange(-12, 13)
        w = (p-1)/(p+1)*float(p)**(-np.abs(levels))
        prob = w.copy()
        prob[[0,-1]] *= p/(p-1)
        check(sum(prob), 1.)
        forward, backward = rate(p)*w[:-1], rate(p)*w[1:]
        # Interior rates label the directed edges by reciprocal ratios.
        jump = (forward+backward)/prob[:-1]
        reverse = (forward+backward)/prob[1:]
        check((jump/reverse)[1:-1], np.where(levels[1:-2] < 0, p, 1/p))
        r = np.sqrt(prob)
        def hess(h):
            grad = np.diff(np.diag(1/(r*h)), axis=0)
            edge = forward*h[1:] + backward*h[:-1]
            return grad.T @ (edge[:, None]*grad) + np.diag(.6**2/h)
        one = np.ones_like(r)
        B = hess(one) - .6**2*np.eye(len(r))
        check(B@r, 0)
        f, y, z = np.sin(.53*levels), np.cos(.32*levels), np.sin(.81*levels+.3)
        for beta in [1., 2., 8.]:
            def cubic(a,b,c):
                h = 1.e-5/beta
                M = (hess(one+beta*h*a)-hess(one-beta*h*a))/(2*h)
                return (r*b)@M@(r*c)
            check(cubic(f,y,z), cubic(y,f,z), 2.e-8)
            slope = -cubic(one,f,f)/((r*f)@hess(one)@(r*f))
            check(slope,beta,2.e-8)
            rows.append([p,beta,rate(p),jump[12]/reverse[12],
                         slope,cubic(f,y,z)-cubic(y,z,f)])
    save('arithmetic', 'prime beta rate forward_reverse_ratio slope symmetry_error', rows)
    print('Jump ratios and cubic slopes passed for five primes.')


def disk():
    # Independent direct rotation on pairs of opposite angles, in real coordinates.
    r, w = grid(48)
    phi = (np.arange(96)+.5)*pi/96
    x = r[:, None]*np.cos(phi)
    mass = (2*r*w)[:, None, None]/(2*len(phi))
    e = np.ones(x.shape + (2,))
    def product(f):
        return np.sum(mass*r[:, None, None]**2*f)
    energy = product(e)
    check(energy, .5)
    def move(s):
        a, b = np.cos(s*x), np.sin(s*x)
        return np.stack([a+b, a-b], axis=-1)
    beta = 8.
    def T(f,g,h):
        return -beta*product(f*g*h)
    rows = []
    for s in np.linspace(0, 8, 161):
        u = move(s)
        D = T(u, u, e)-T(e, e, move(-s))
        direct = -D/(beta*energy)
        check(D, -beta*product((u-e)**2)/2)
        bessel = (4*w*r**3)@(1-j0(s*r))
        check(direct,bessel)
        rows.append([s,direct,bessel])
    save('translations','scaled_distance cubic_discrepancy Bessel_integral',rows)
    print(f'Discrepancy at one inverse band scale {rows[20][1]:.12f}')
    check(rows[20][1], .15902553647547)
    return rows

def force():
    r, w = grid(128)
    rows = []
    for t in np.geomspace(1, 128, 113):
        total = t*(w@np.exp(-t*r))
        soft = t*((w*r**2)@np.exp(-t*r))
        check(total, 1-np.exp(-t))
        check(soft, (2-(t*t+2*t+2)*np.exp(-t))/(t*t))
        delta = 1/t
        F = 4*(w*r**3)@((delta*r)**2)
        check(F, 2*delta**2/3)
        rows.append([t,total,soft,F])
    save('static','scaled_separation total projected_for_w_u2 energy_fraction_at_inverse_scale', rows)
    # Put the massless fraction at the smallest r to check the worst case.
    for chi in [.25, .5, 1.]:
        for a in np.linspace(.01, 1., 100):
            val = 4*a**4*((w*r**3)@(1-j0(a*chi*r)))
            if val < 5*chi**2*a**6/32 - 1.e-15:
                raise AssertionError('lower bound')
    print(f'Projected coefficient at t = 128 for w(u) = u^2 is {soft:.12f}')
    return rows


def tensors():
    eta = np.diag([-1., 1., 1., 1.])
    q = np.array([1.,0.,0.,1.])
    rng = np.random.default_rng(178)
    def source(A):
        t = np.zeros((4,4))
        t[1:3,1:3] = A
        t[3,1:] = rng.standard_normal(3)
        t[1:,3] = t[3,1:]
        t[0,1:] = -t[3,1:]
        t[1:,0] = t[0,1:]
        t[0,0] = t[3,3]
        check(q@t,0)
        return t
    def tr(A):
        return np.trace(A)
    def pole(T,S,b):
        return tr(eta@T@eta@S)-b*tr(eta@T)*tr(eta@S)
    poses = [source(A/sqrt(2)) for A in
             (np.diag([1.,-1.]), np.array([[0.,1.],[1.,0.]]), np.eye(2))]
    rows = []
    for b in [.5,.375,.25,0.,-.5]:
        M = np.array([[pole(T,S,b) for T in poses] for S in poses])
        check(M, np.diag([1,1,1-2*b]))
        for _ in range(50):
            x,y = rng.normal(size=(2,3))
            check(pole(sum(a*t for a,t in zip(x,poses)),sum(a*t for a,t in zip(y,poses)),b), x@M@y)
        kappa = 4*pi/(1-b)
        ratio = kappa/(8*pi)
        check(ratio,1/(1+M[2,2]))
        rows.append([b,*np.diag(M),kappa,ratio])
    save('pole','b plus cross trace kappa_if_G_far_one area_over_far', rows)
    print('Conserved null-source residues agree for 250 random pairs.')
    return rows


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--plot',action='store_true')
    args = cli.parse_args()
    stress()
    graph()
    delta = disk()
    tails = force()
    poles = tensors()
    if args.plot:
        from figures import draw
        draw(delta,tails,poles)
    print('All finite tests passed. No gravitational coefficient was fitted.')
