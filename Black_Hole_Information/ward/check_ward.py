"""Numerical witnesses for the Ward study. Run from the directory containing this file."""
import argparse
import csv
from itertools import combinations
from math import lcm, log, log1p, pi, sqrt, sin, cos, acos
import numpy as np
from numpy.testing import assert_allclose as check
from scipy.special import xlogy
from scipy.optimize import brentq
from scipy.linalg import expm

from ranks import H, CO, systems, rank, rays, lower, plane

eta = np.diag([-1., 1., 1., 1.])


def close(x, y, tol=3e-10):
    check(x, y, atol=tol, rtol=tol)


def save(name, labels, rows):
    with open(name+'.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(labels.split())
        w.writerows(rows)


def clock():
    # Gibbs-source derivatives computed independently from the 4 by 4 matrices.
    a = np.zeros((4, 4))
    a[3, 0] = 1.
    ops = np.array([a+a.T, 1j*(a-a.T), np.diag([1., 0., 0., -1.])])
    rows = []
    for q in (1.5, 2, 3, 5):
        for h in (-.2, 0., .5):
            z = log(q)+h

            def fn(t):
                r = np.hypot(z, t)
                return np.tanh(r/2)*t/r-.2

            mag = brentq(fn, 0., 3.)
            for angle in np.arange(8)*pi/4:
                v = np.array([mag*cos(angle), mag*sin(angle), z])
                r = np.linalg.norm(v)
                state = expm(np.einsum('a,aij->ij', v, ops))
                close(np.trace(state), 2+2*np.cosh(r))
                state /= np.trace(state)
                m = np.einsum('ij,aji->a', state, ops).real
                close(m, v*np.tanh(r/2)/r)
                close(v[0]*m[1]-v[1]*m[0], 0.)
                close(np.linalg.norm(m[:2]), .2)
            rows.append([q, h, mag, .1, m[2], 1-m[2]])
    save('clock', 'q density_source shear_source coherence Z occupation', rows)
    print('96 arithmetic Gibbs states passed the phase identity at fixed coherence.')


def rates(limit=640):
    running = 1
    terms = []
    for j in range(1, limit+1):
        running = lcm(running, j)
        terms.append(log1p(1/j)/running)
    tail = np.cumsum(terms[::-1])[::-1]
    return tail/tail[0]


def binary(m, h):
    return xlogy(m, m/h)+xlogy(1-m, (1-m)/(1-h))


def tradeoff(p, r):
    h = 2/(p+1)
    cap = 4*h*(1-h)
    if r <= cap:
        # Unit modulus on the two parts.
        m = h
        phase = acos(max(-1., 1-2*r/cap))
    else:
        m = (sqrt((1-h)*r)-sqrt(h*(1-r)))**2
        phase = pi
    v = np.array([sqrt(1-m), np.exp(1j*phase)*sqrt(m)])
    ground = np.array([sqrt(1-h), sqrt(h)])
    close(1-abs(ground@v)**2, r)
    return m, binary(m, h)


def bands():
    al = rates()
    primes = [p for p in range(5, 200) if all(p % k for k in range(2, int(sqrt(p))+1))]
    rows, curve = [], []
    for p in primes:
        h = 2/(p+1)
        cap = 4*h*(1-h)
        d = (p+1)*al[p-1]
        # Finite chain: aggregate the tails at +/-12, keeping all crossing weights.
        ix = np.arange(-12, 13)
        w = (1-h)*np.power(float(p), -abs(ix))
        w0 = w.copy()
        w[[0, -1]] *= p/(p-1)
        close(w.sum(), 1.)
        grad = np.diff(np.eye(len(ix)), axis=0)/np.sqrt(w)
        mat = grad.T @ np.diag((w0[:-1]+w0[1:])/(p+1)) @ grad
        eig, basis = np.linalg.eigh(mat)
        close(eig[0], 0.)
        if eig[1] < (1-1/sqrt(p))**2-1e-10 or eig[-1] > (1+1/sqrt(p))**2+1e-10:
            raise AssertionError('one-prime spectral interval')
        flip = np.sqrt(w)*np.where(ix == 0, 1., -1.)
        close(np.sum((basis[:, 1:].T@flip)**2), cap)
        close(cap, 8*(p-1)/(p+1)**2)
        _, cost = tradeoff(p, 1.)
        close(cost, (1-2*h)*log((1-h)/h))
        rows.append([p, d, 1/sqrt(d), eig[1], eig[-1], cap, cost])
        if p in (11, 31, 101, 199):
            for r in np.linspace(0., 1., 101):
                m, penalty = tradeoff(p, r)
                curve.append([p, r, m, penalty])
    save('bands', 'prime d tuned_scale chain_low chain_high phase_cap unit_cost', rows)
    save('cost', 'prime fraction mass_off_zero relative_entropy', curve)
    print(len(rows), 'prime chains and 404 optimal amplitudes checked.')
    rng = np.random.default_rng(515)
    for p in (7, 11, 31, 101):
        h = 2/(p+1)
        w = np.array([1-h, h/2, h/2])
        for _ in range(200):
            psi = rng.normal(size=(3, 7))+1j*rng.normal(size=(3, 7))
            psi /= np.linalg.norm(psi)
            rr = 1-np.linalg.norm(np.sqrt(w)@psi)**2
            penalty = np.sum(xlogy(abs(psi)**2, 7*abs(psi)**2/w[:, None]))
            if penalty < tradeoff(p, rr)[1]-2e-12:
                raise AssertionError('entropy lower bound')
    print('800 random conditional vectors passed the entropy inequality.')
    return rows, curve


def moments():
    al = rates()
    rows = []
    for p in (2, 3, 5):
        h, alpha = 2/(p+1), al[p-1]
        energy = 2*(1-h)*(1+1/p)*alpha
        norm2 = (1-h)*alpha**2*(4*(1+1/p)**2+2*(p+1)**2/p)
        for n in (2, 4, 8, 16, 32, 64, 128, 256, 512):
            s = 1.
            v = np.exp(1j*s/(n*sqrt(energy)))-1
            mean = n*n*energy*abs(v)**2
            second = n**4*norm2*abs(v)**2
            weight = h*(1-h)*abs(v)**2
            close(mean, 4*n*n*energy*sin(s/(2*n*sqrt(energy)))**2)
            close(weight, 1-abs(1+h*v)**2)
            rows.append([p, n, mean, second, weight, abs(v)*sqrt(h)])
    save('moments', 'prime scale first_moment second_moment excited_weight distance', rows)
    print('27 moment and spectral-weight tests passed.')
    return rows


def einstein(q, h):
    u, t, q2 = h@eta@q, np.trace(eta@h), q@eta@q
    return (q2*h + t*np.outer(q, q)-np.outer(q, u)-np.outer(u, q)
            + eta*(q@eta@u-q2*t))/2


def components(v):
    a = np.zeros((4, 4))
    for (i, j), val in zip(H, v):
        a[i, j] = a[j, i] = val
    return a


def encode():
    # Build three candidate quadratic forms without using the Ward rows.
    # Values on coordinate sums recover the mixed coefficients.
    def actions(q, h):
        t, q2 = np.trace(eta@h), q@eta@q
        r = q2*t-q@eta@h@eta@q
        return np.array([np.sum((eta@h@eta)*einstein(q, h)), t*r, q2*t**2])

    def coeff(q):
        eye = np.eye(10)
        vals = np.array([actions(q, components(v)) for v in eye])
        return np.array([(actions(q, components(eye[a]+eye[b]))-vals[a]-vals[b])/2
                         for a, b in CO])

    eye = np.eye(4)
    pure = [coeff(v) for v in eye]
    return np.stack([pure[a] if a == b else coeff(eye[a]+eye[b])-pure[a]-pure[b]
                     for a, b in H], axis=1).reshape(-1, 3)


def matrices():
    for ray in rays:
        close(eta@ray, lower(ray))
        close(eta@ray @ np.array(ray), 0.)
    for ids in combinations(range(5), 4):
        if abs(np.linalg.det(np.array(rays)[list(ids)])) < .5:
            raise AssertionError('dependent frame')
    for x, y in combinations(rays, 2):
        u, v = plane(x, y)
        close(np.array([x, y])@np.array([u, v]).T, 0.)
        if np.linalg.matrix_rank([u, v]) < 2:
            raise AssertionError('dependent screen')
    nulls = [0, 10, 40, 30, 100, 40, 10, 3, 1, 1, 1]
    rows = []
    candidates = encode()
    if np.linalg.matrix_rank(candidates) != 3:
        raise AssertionError('missing independent forms')
    for (name, n, rr), null in zip(systems(), nulls, strict=True):
        a, b = rank(rr, 1009), rank(rr, 1013)
        if a != b or n-a != null:
            raise AssertionError('unexpected rank for '+name)
        data = np.zeros((len(rr), n))
        for i, row in enumerate(rr):
            for j, z in row.items():
                data[i, j] = z
        nonzero = np.linalg.norm(data, axis=1)
        mat = data[nonzero > 0]/nonzero[nonzero > 0, None]
        s = np.linalg.svd(mat, compute_uv=False)
        close(s[a:], 0.)
        if s[a-1] < 1.e-7:
            raise AssertionError('unresolved singular value')
        if n == 550 and name != 'balanced_boosts_weyl':
            residual = data@candidates
            close(residual[:, 0], 0.)
            if name in ('volume_preserving', 'five_rays_balanced', 'balanced_two_boosts'):
                close(residual, 0.)
        if name == 'balanced_boosts_weyl':
            close(data@(candidates[:, 0]+.5*candidates[:, 1]-.1875*candidates[:, 2]), 0.)
        rows.append([name, n, len(rr), len(mat), a, b, n-a, s[a-1], 1/s[a-1]])
    save('ranks', 'tests coefficients rows nonzero_rows rank1009 rank1013 nullity_mod '
         'smallest_positive inverse', rows)
    print('Eleven polynomial systems checked modulo 1009 and 1013 and by SVD.')
    print('Row-normalized inverse for the final single-dilation test =', round(rows[-3][-1], 5))
    return rows


def symbols():
    rng = np.random.default_rng(2354)
    rows = []
    vecs = [components(v) for v in np.eye(10)]
    for kind in ('spacelike', 'timelike', 'null'):
        for i in range(50):
            k = rng.normal(size=3)
            k /= np.linalg.norm(k)
            omega = {'spacelike': .37, 'timelike': 1.7, 'null': 1.}[kind]
            q = np.r_[-omega, k]
            e = np.array([[np.sum(h*(eta@einstein(q, t)@eta)) for h in vecs] for t in vecs])
            close(e, e.T)
            r = np.linalg.matrix_rank(e, tol=1.e-9)
            if r != (4 if kind == 'null' else 6):
                raise AssertionError('kernel dimension')
            gauge = [np.outer(q, a)+np.outer(a, q) for a in np.eye(4)]
            for g in gauge:
                close(einstein(q, g), 0.)
            u = rng.normal(size=3)
            u -= k.dot(u)*k
            u /= np.linalg.norm(u)
            v = np.cross(k, u)
            TT = [(np.outer(u, u)-np.outer(v, v))/sqrt(2),
                  (np.outer(u, v)+np.outer(v, u))/sqrt(2)]
            tensors = [np.pad(h, ((1, 0), (1, 0))) for h in TT]
            if np.linalg.matrix_rank(np.array(gauge+tensors).reshape(6, 16)) != 6:
                raise AssertionError('shears dependent modulo gauge')
            for h in tensors:
                close(einstein(q, h), (q@eta@q)*h/2)
            h = components(rng.normal(size=10))
            E = einstein(q, h)
            close(q@eta@E, 0.)
            close(E[0, 0], (np.trace(h[1:, 1:])-k@h[1:, 1:]@k)/2)
            # Double epsilon form on a pair of rank-one covariant tensors.
            a, b = rng.normal(size=(2, 4))
            m = np.array([q, a, b])
            w = np.array([(-1)**j*np.linalg.det(np.delete(m, j, axis=1)) for j in range(4)])
            close(w@eta@w, 2*(eta@a)@einstein(q, np.outer(b, b))@(eta@a))
            rows.append([kind, i, *q, r, 10-r-4, E[0, 0]])
    save('symbols', 'kind sample cov0 cov1 cov2 cov3 rank physical_kernel density', rows)
    print('150 metric symbols passed the divergence, constraint, rank and shear tests.')


def scalar():
    rows = []
    # Fix g^2=Lambda=1. The physical static coupling is then one.
    for frac in (1., .8, 2/3, .5, .25):
        kappa = 8*pi*frac
        s = 4*pi*(1-frac)
        for angle in np.arange(13)*pi/24:
            n = np.array([cos(angle), sin(angle)])
            x = np.diag([1., 0.])
            y = np.outer(n, n)
            signal = kappa*np.sum((x-.5*np.eye(2))*y)+s
            close(signal/(4*pi), 1-frac+frac*cos(2*angle))
            close((kappa/2+s)/(4*pi), 1.)
            rows.append([frac, angle, kappa, s, signal/(4*pi), kappa/(8*pi)])
        for omega, k in ((1., .4), (.3, 1.), (.2, .2)):
            v = np.array([k, omega, 0., 0.])
            t = np.outer(v, v)
            tr = np.trace(t@eta)
            close(kappa*np.sum(t*(eta@t@eta))+(s-kappa/2)*tr**2, 4*pi*tr**2)
    save('exchange', 'tensor_fraction angle kappa scalar normalized_response focusing_ratio', rows)
    print('Five static, longitudinal and orthogonal-stress calibrations passed.')




def trace_model():
    # Invert the 10-component quadratic form on the quotient by three gauge directions.
    hh = np.array([components(v) for v in np.eye(10)])
    phi = np.trace(eta@hh, axis1=1, axis2=2)/4
    kappa, z = 2., .75
    e = np.diag([1., 0., 0., 0.])
    sources = [e, np.diag([0., 0., 1., 0.]), np.diag([0., 0., 0., 1.])]
    rows = []
    for b in (-.25, 0., .5, 1.):
        u = hh + (b-1)*phi[:, None, None]*eta

        def kernel(q, mass2):
            responses = np.array([einstein(q, h) for h in u])
            A = np.einsum('aij,bij->ab', eta@u@eta, responses)/(2*kappa)
            return A+(mass2+z*q@eta@q)*np.outer(phi, phi)

        for mass2 in (0., .4):
            null = kernel(np.array([-1., 1., 0., 0.]), mass2)
            modes = 7-np.linalg.matrix_rank(null, tol=1.e-10)
            if modes != (2 if mass2 else 3):
                raise AssertionError('wrong count of null modes in trace model')
            for k in (.02, .1, .5, 1., 3.):
                q = np.array([0., k, 0., 0.])
                A = kernel(q, mass2)
                close(A, A.T)
                if np.linalg.matrix_rank(A, tol=1.e-11) != 7:
                    raise AssertionError('unexpected static rank')
                pinv = np.linalg.pinv(A, rcond=1.e-12)
                for T in sources:
                    def vertex(S):
                        return np.einsum('aij,ij->a', eta@hh@eta, S)/2
                    sol = pinv@vertex(T)
                    close(A@sol, vertex(T))
                    for S in sources:
                        prod = np.trace(eta@T)*np.trace(eta@S)
                        grav = kappa*(np.sum((eta@T@eta)*S)-prod/2)/k**2
                        scalar_part = (1-b)**2*prod/(4*(mass2+z*k**2))
                        close(vertex(S)@sol, grav+scalar_part, 2e-8)
                rows.append([b, mass2, k, modes, k*k*vertex(e)@pinv@vertex(e),
                             kappa/2, k*k*(1-b)**2/(4*(mass2+z*k**2))])
    save('trace', 'mixing mass_term momentum modes static_scaled tensor scalar_scaled', rows)
    print('40 direct inversions and 360 source contractions passed in the trace model.')


def scores():
    rows = []
    al = rates()
    # Finite record with the height choice and three pairs of shift choices.
    for u in (1., .3, .1, .03, .01):
        for p in (2, 3, 5):
            w = (p-1)/(p+1)
            v = w/p
            weights = np.array([w, v, v, 1-w-2*v])
            # j=0,1,-1,others. Each shifted indicator changes only at one edge.
            for phi in (np.ones(4), np.array([1., 0., 0., 0.])/sqrt(w)):
                jumps = [phi[1]-phi[0], phi[0]-phi[1]]
                choices = [(1., u*phi)]
                for r in (2, 3, 5):
                    for i in (1, 2):
                        change = np.zeros(4)
                        if r == p:
                            change[[0, i]] = jumps
                        choices.append((al[r-1], change))
                W = sum(x for x, _ in choices)
                direct, gradient = [], []
                for wgt, field in choices:
                    for sign in (-1, 1):
                        for prob, x, y in zip(weights, phi, field):
                            base = prob*wgt/(2*W)
                            direct.append((base, sign*x))
                            gradient.append((base, sign*y*sqrt(W)))

                def hessian(values):
                    prob, f = np.array(values).T
                    close(prob.sum(), 1.)
                    close(prob@f, 0.)
                    eps = .0002
                    # D((1+eps*f) P || P), averaged over +eps and -eps.
                    exact = prob@(f*f)
                    est = sum(prob@((1+t*f)*np.log1p(t*f)) for t in (eps, -eps))/eps**2
                    close(est, exact, 2e-7)
                    return exact

                a, b = hessian(direct), hessian(gradient)
                close(a, 1.)
                close(b, u**2+2*al[p-1]*(w+v)*jumps[0]**2)
                rows.append([p, u, 'constant' if phi[1] else 'central', a, b])
    save('scores', 'prime height profile direct_curvature difference_curvature', rows)
    print('60 relative entropy curvatures checked against finite arithmetic records.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    options = parser.parse_args()
    clock()
    b, curves = bands()
    m = moments()
    r = matrices()
    symbols()
    scalar()
    trace_model()
    scores()
    if options.plot:
        from figures import draw
        draw(b, curves, m)
    print('All finite tests passed. The spacetime lifts are conditional.')
