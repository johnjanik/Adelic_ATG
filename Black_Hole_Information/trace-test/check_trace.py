"""Finite and asymptotic checks for the trace detection and energy study."""
import argparse
import csv
from math import pi, sqrt, log, sin, cos, exp

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import roots_legendre, gammainc


def check(x, y, tol=2e-10):
    assert_allclose(x, y, atol=tol, rtol=tol)


def save(filename, labels, rows):
    with open(filename+'.csv', 'w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(labels.split())
        writer.writerows(rows)


def kl_part(x):
    # Evaluate (1+x)log(1+x)-x even when x is tiny.
    x = np.asarray(x)
    series = x*x*(.5+x*(-1/6+x*(1/12+x*(-1/20+x/30))))
    return np.where(np.abs(x) < .001, series, (1+x)*np.log1p(x)-x)


def finite():
    rows = []
    for q in (1.5, 2., 3., 7.):
        a, b = q/(1+q), 1/(1+q)
        gap, beta = a-b, log(q)
        for n in (1, 4, 16, 64, 256, 1024, 4096, 16384, 65536, 262144):
            t = 1/sqrt(n)
            loss = gap*sin(t)**2
            full = n*beta*loss
            diag = n*(a*kl_part(-loss/a)+b*kl_part(loss/b))
            pop = np.diag([a, b])
            rot = np.array([[cos(t), -sin(t)], [sin(t), cos(t)]])
            rho = rot@pop@rot.T
            check(np.diag(rho), [a-loss, b+loss])
            check(full, n*(np.diag(pop)@np.log([a, b])
                           - np.diag(rho)@np.log([a, b])), 5.e-10)
            if diag < 0 or diag > full+1.e-12:
                raise AssertionError('data processing')
            rows.append([q, n, full, diag, n*diag, gap*beta, gap**2/(2*a*b)])
    save('rotation', 'q copies full position scaled_position full_limit scaled_limit', rows)
    print('40 two-level rotations checked.')
    return rows


def blocks():
    rng = np.random.default_rng(9214)
    rows = []
    for ntrial in range(24):
        q = np.array([1., 1.5, 2., 3., 5., 7.])
        p = 1/q
        p /= p.sum()
        m = np.diag(p)
        h = np.diag(-np.log(p))
        a = rng.standard_normal((6, 6))+1j*rng.standard_normal((6, 6))
        a += a.conj().T.copy()
        np.fill_diagonal(a, 0.)
        a /= np.linalg.norm(a, 2)
        sigma = m@a@np.diag(1/p)
        s = max(np.linalg.norm(sigma, 2), 1.)
        derivative = 1j*(a@m-m@a)
        check(derivative.diagonal(), 0.)
        sld = 2*derivative/(p[:, None]+p[None, :])
        check((m@sld+sld@m)/2, derivative)
        qfi = np.trace(m@sld@sld).real
        eig, axes = np.linalg.eigh(sld)
        prob = (axes.conj().T@m@axes).diagonal().real
        slopes = (axes.conj().T@derivative@axes).diagonal().real
        check(np.sum(slopes**2/prob), qfi)
        # Modular motion of the optimal centered unit-variance observation.
        obs = sld / sqrt(qfi)
        va = obs*np.sqrt(p)[None, :]
        xi = a*np.sqrt(p)[None, :]
        freq = np.log(p)[None, :]-np.log(p)[:, None]
        filtered = va*np.tanh(freq/2)
        check(np.vdot(va, va).real, 1.)
        check(np.vdot(va, xi).imag, np.vdot(filtered, xi).imag)
        check(4*np.vdot(va, xi).imag**2, qfi)
        motion = 2*np.sum(abs(va)**2*(-np.expm1(-freq**2/2)))
        limit = 2*np.vdot(xi, xi).real*motion
        middle = 4*np.vdot(xi, xi).real*np.vdot(filtered, filtered).real
        if qfi > middle+1.e-12 or middle > limit+1.e-12:
            raise AssertionError('modular motion estimate')
        e = np.log(q)
        response = sum((e[i]-e[j])*(p[j]-p[i])*abs(a[i, j])**2
                       for i in range(6) for j in range(i))
        check(qfi, 4*sum(abs(a[i, j])**2*(p[i]-p[j])**2/(p[i]+p[j])
                         for i in range(6) for j in range(i)))
        if qfi > 2*response+1.e-12:
            raise AssertionError('quantum Fisher bound')
        for n in (32, 128, 512, 2048):
            t = n**(-.5)
            U = expm(1j*t*a)
            out = (U@m@U.conj().T).diagonal().real
            g = out/p
            check(g, (U@expm(-1j*t*sigma)).diagonal())
            if max(abs(g-1)) > 2*t*t*s*s*exp(2*t*s):
                raise AssertionError('likelihood estimate')
            dm = n*np.dot(out-p, h.diagonal())
            dp = n*np.dot(p, kl_part(g-1))
            if dp > 4*s**4*exp(4*s*t)/n or dp > dm:
                raise AssertionError('entropy estimate')
            rows.append([ntrial, n, max(abs(g-1)), dm, response, dp, qfi, qfi/(2*response),
                         motion, middle, limit])
    save('blocks', 'trial copies max_error energy limiting_energy position qfi ratio motion2 filtered_bound motion_bound', rows)
    print('96 multi-arrow states passed the entropy, optimal readout and modular motion tests.')


def profile(v, order=0):
    z = pi*(v-1.)
    a = sqrt(8/(5*pi**3))
    if order:
        return 4*pi*a*np.sin(z)**3*np.cos(z)
    return a*np.sin(z)**4


def integrand(k, width=24.):
    # h(y)=2 sin^4(pi y / width) sqrt(width)/(sqrt(5) pi^2) on [0,width].
    # Return the k-density of the modular energy. The Mellin phase cancels.
    z = k*width/(2*pi)
    a = 2*sqrt(width/5)/pi**2
    shift = .375*np.sinc(z)+.25*(np.sinc(z-1)+np.sinc(z+1))
    shift += .0625*(np.sinc(z-2)+np.sinc(z+2))
    return 2*pi*(k*a*width*shift)**2


def packets():
    def integrate(fn, bounds=(1., 2.)):
        return quad(fn, *bounds, epsabs=5.e-13, epsrel=5.e-13)[0]

    plus = pi*integrate(lambda v: profile(v, 1)**2)
    boost = 2*pi**2*integrate(lambda v: v*profile(v, 1)**2)
    minus = pi/8*integrate(lambda v: profile(v)**2)
    check([plus, boost, minus], [1., 3*pi, 7/(128*pi**2)])
    # Independent Mellin quadrature on log v and positive frequencies.
    x, w = roots_legendre(280)
    y, wy = (x+1)*log(2)/2, w*log(2)/2
    grid = (np.arange(2401)/10.)[:, None]
    F = np.exp(1j*grid*y)@(wy*profile(np.exp(y)))
    k = grid[:, 0]
    density = 2*pi*k**2*abs(F)**2
    mellin = np.trapezoid(density, k)
    ratio = np.ones_like(k)
    ratio[1:] = np.tanh(pi*k[1:])/(pi*k[1:])
    qfi = 2*np.trapezoid(density*ratio, k)
    check(mellin, boost, 3.e-8)
    # Check positive frequency current energies directly in momentum.
    x, w = roots_legendre(400)
    v = (x+3)/2
    hat = np.exp(1j*grid*v)@(w*profile(v)/2)
    xi = (1j*k)*hat
    check(np.trapezoid(abs(xi)**2, k), plus, 5.e-9)
    check(np.trapezoid(abs(hat)**2, k),
          8*minus, 5.e-9)
    rows = []
    for R in 2.**np.arange(15):
        def values(a):
            return 2*pi**2*integrate(lambda v: max(v-a/R, 0.)*profile(v, 1)**2)
        D0, D1 = values(0.), values(.5)
        check(D0-D1, pi/R)
        left = 2*pi**2*integrate(lambda v: max(1.5-v, 0.)*profile(v, 1)**2)
        check(D0-values(1.5*R)+left, 3*pi)
        rows.append([R, D0, D1, plus/R, minus/R, (plus+minus)/R,
                     (plus+minus)/(R*D0), qfi])
    save('packets', 'R K0 Khalf Pplus Pminus Hphysical H_over_K qfi', rows)
    print('15 packet scales checked in position and frequency. Mellin energy %.9f, QFI %.9f.'
          % (mellin, qfi))
    return rows


def arithmetic():
    # Wide log-coordinate profile for a separate finite primitive lattice check.
    width = 24.
    freq = np.linspace(0., 6., 12001)
    check(np.trapezoid(integrand(freq), freq), 1., 5.e-10)
    # Cross check the closed trigonometric formula at non-integer frequencies.
    for k in (0., .03, .19, .3, .87, 1.2):
        h = lambda y: 2*sqrt(width/5)/pi**2*sin(pi*y/width)**4
        re = quad(lambda y: h(y)*cos(k*y), 0., width)[0]
        im = quad(lambda y: h(y)*sin(k*y), 0., width)[0]
        check(2*pi*k**2*(re**2+im**2), integrand(k))
    sizes = [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]
    sums = {}
    acc = 0.
    count = 0
    for a in range(2, max(sizes)+1):
        den = np.arange(1, a)
        q = a/den[np.gcd(a, den) == 1]
        count += q.size
        acc += (q@integrand(np.log(q)/(2*pi)))/(2*pi)
        if a in sizes:
            sums[a] = (count, acc)
    rows = []
    for L in sizes:
        m, value = sums[L]
        for R in (1, 2, 4):
            if L//R not in sums:
                continue
            sub, val = sums[L//R]
            check(R*R*val/m, (R*R*sub/m)*(val/sub))
            rows.append([L, R, m, sub, R*R*sub/m, R*R*val/m])
    save('lattice', 'height scale labels active normalization modular_cost', rows)
    print('%d primitive rational labels counted in the largest lattice.' % count)


def sieve(limit):
    isp = np.ones(limit+1, bool)
    isp[:2] = False
    for j in range(2, int(sqrt(limit))+1):
        if isp[j]:
            isp[j*j::j] = False
    return np.flatnonzero(isp)


def prime_product():
    primes = sieve(2000000)
    p = primes.astype(float)
    # g = (2/sqrt(3))*(1_{a=1 mod 3}-1_{a=2 mod 3})
    factor = np.ones_like(p)
    factor[primes % 3 == 2] = (1-2*p[primes % 3 == 2]/(p[primes % 3 == 2]+1)**2)**2
    factor[primes == 3] = .75
    # Character of numerator times character of denominator, conditioned on units at 3.
    both = np.ones_like(p)
    both[primes % 3 == 2] = ((p[primes % 3 == 2]-1)/(p[primes % 3 == 2]+1))**4
    both[primes == 3] = .5
    weights, weights2 = np.cumprod(factor), np.cumprod(both)
    check(np.sum(np.r_[1., weights[:-1]]-weights)+weights[-1], 1.)
    for i, r in enumerate(primes[:70]):
        j = np.arange(-80, 81)
        w = (r-1)/(r+1)*r.astype(float)**(-abs(j))
        if r == 3:
            check([w[j <= 0].sum(), w[j == 0].sum()], [factor[i], both[i]])
        else:
            c = 1 if r % 3 == 1 else -1
            check((w@(c**np.maximum(j, 0)))**2, factor[i])
            check((w@(c**abs(j)))**2, both[i])
    grid = np.unique(np.r_[np.geomspace(1, len(p), 161).astype(int)-1,
                           np.searchsorted(p, [11, 101, 1009, 10007, 100003]), len(p)-1])
    rows = [[primes[i], weights[i], weights[i]*log(p[i])**2,
             weights2[i], weights2[i]*log(p[i])**4] for i in grid]
    save('survival', 'prime one_unit rescaled_one two_units rescaled_two', rows)
    print('%d prime factors in the two character products. Last scaled weights %.6g, %.6g.'
          % (len(p), rows[-1][2], rows[-1][4]))
    return primes, weights, rows


def log_rates(primes, cutoff):
    # Evaluate through cutoff without floating underflow of reciprocal lcm.
    log_increment = np.zeros(cutoff+1)
    for p in primes:
        if p > cutoff:
            break
        power = int(p)
        while power <= cutoff:
            log_increment[power] = log(p)
            power *= int(p)
    log_L = np.cumsum(log_increment)
    log_mass = np.log(np.log1p(1/np.arange(1, cutoff+1)))-log_L[1:]
    tails = np.logaddexp.accumulate(log_mass[::-1])[::-1]
    return np.log1p(primes[primes <= cutoff])+tails[primes[primes <= cutoff]-1]-tails[0]


def chi(primes, weights):
    # Work in log squared energy throughout. Each first excited prime gives
    # an interval, not a single eigenvalue. Enclose the omitted contribution.
    cap = 300000
    ld = log_rates(primes, cap)
    n = np.searchsorted(primes, 150000)
    check(ld[:n], log_rates(primes, 200000)[:n], 1.e-11)
    check(exp(ld[0]), .8530905204009992)
    p = primes[:len(ld)].astype(float)
    low = ld+2*np.log1p(-1/np.sqrt(p))
    high = np.logaddexp.accumulate((ld+2*np.log1p(1/np.sqrt(p)))[::-1])[::-1]
    # Add conservative bound for the infinite rate tail from L_j >= 2^j/(j+1).
    high = np.logaddexp(high, log(200.*(cap+1)**2)-cap*log(2))
    prob = np.r_[1., weights[:n-1]]-weights[:n]
    out = []
    for L in np.geomspace(8., 100000., 65):  # t=exp(-L), delta^2=exp(-L/2)
        def benefit(lb):
            return np.maximum(0., np.logaddexp(-L, -.5*L)-np.logaddexp(-L, lb))
        tail = weights[n-1]
        lower = prob@benefit(high[:n])+tail*benefit(high[n])
        upper = prob@benefit(low[:n])+tail*benefit(-np.inf)
        if lower > upper+1.e-10 or lower <= 0:
            raise AssertionError('bad spectral bracket')
        out.append([L, lower, upper, lower*log(L)**2/L, upper*log(L)**2/L,
                    1/upper, 1/lower])
    save('response', 'minus_log_t chi_low chi_high scaled_low scaled_high energy_low energy_high', out)
    print('65 response brackets. At -log(t)=100000, susceptibility estimates %.8f and %.8f.'
          % (out[-1][1], out[-1][2]))
    return out


def static():
    rows = []
    # Analytic operator norm over the mark variables uses a soft spectral limit.
    for t in 10.**(-np.arange(1., 11)):
        for a in (0., .25, .5, 1., 2.):
            # u^(2a) in squared response. z = log(1+u^2/t).
            upper = log(1+1/t)
            x, w = roots_legendre(160)
            z = (x+1)*upper/2
            sq = t*np.expm1(z)
            response = upper/2*np.sum(w*sq**a)
            independent = quad(lambda v: (t*np.expm1(v))**a, 0., upper,
                               epsabs=2e-11, epsrel=2e-11)[0]
            # Fractional powers require integration with the endpoint singularity removed.
            if a in (.25, .5):
                z = upper*((x+1)/2)**4
                response = np.sum(2*upper*w*((x+1)/2)**3*(t*np.expm1(z))**a)
            check(response, independent, 2.e-8)
            if a == 0:
                check(response, upper)
            if a == 1:
                check(response, 1-t*upper)
            if a and response > 1/a + 1.e-9:
                raise AssertionError('weighted criterion')
            rows.append([t, a, response, (1/a if a else 'infinite')])
    save('static', 't power susceptibility limit', rows)

    soft = []
    for d in (.5, .2, .1, .05, .025, .01):
        # piecewise-constant unit-norm radial functions. Average and an invisible sign.
        x, w = roots_legendre(60)
        u2 = np.r_[(x+1)*d**2/4, (x+3)*d**2/4]
        weights = np.tile(w*d**2/4, 2)
        for amplitude, name in ((np.ones(len(u2))/d, 'constant'),
                                (np.sign(d*d/2-u2)/d, 'opposite')):
            avg = weights@amplitude
            check(weights@(amplitude**2), 1.)
            check(avg, d if name == 'constant' else 0.)
            cost = weights@(amplitude**2*u2)
            check(cost, d*d/2)
            soft.append([d, name, avg, avg*avg, cost, cost+.75])
    save('soft', 'delta profile average information radial_energy energy_if_gap_added', soft)
    print('50 weighted static integrals and 12 soft profiles checked.')


def heat():
    # Differentiate the 2 by 2 compressed exponential in the constant/mark plane.
    # At a uniform background contrast with a mark, H'_0(f)1=-(B+u^2)f.
    from scipy.linalg import expm_frechet
    rows = []
    grid, weights = roots_legendre(80)
    for z in (0., .1, 1., 10., 100.):
        for y in np.geomspace(.001, 50., 45):
            f = (1-exp(-z))*(-np.expm1(-y))
            f += (1. if z == 0 else -np.expm1(-z)/z)*gammainc(2, y)
            direct = 0.
            for x, w in zip((grid+1)*y/2, weights*y/2):
                A = -np.diag([x, x+z])
                E = np.array([[0., z+x], [z+x, 0.]])
                direct += w*expm_frechet(A, E, compute_expm=False)[1, 0]
            check(f, direct, 5e-9)
            rows.append([z, y, f])
    save('heat', 'tau_b tau_delta_squared response', rows)
    print('225 heat derivatives checked with matrix exponentials.')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    rotation = finite()
    blocks()
    wave = packets()
    arithmetic()
    p, weights, survival = prime_product()
    response = chi(p, weights)
    static()
    thermal = heat()
    if args.plot:
        from figures import draw
        draw(rotation, wave, survival, response, thermal)
    print('All checks passed. The physical identification is conditional.')
