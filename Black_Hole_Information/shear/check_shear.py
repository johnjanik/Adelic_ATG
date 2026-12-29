"""Finite checks for the modular shear study. Python 3.10 or later."""
import argparse
import csv
from functools import reduce

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre, xlogy


def check(x, y, tol=2.e-11):
    assert_allclose(x, y, atol=tol, rtol=tol)


def save(name, labels, rows):
    with open(name + '.csv', 'w', newline='') as f:
        table = csv.writer(f, lineterminator='\n')
        table.writerow(labels.split())
        table.writerows(rows)


def power(a, n):
    return reduce(np.kron, [a] * n)


def entropy(state):
    eig = np.linalg.eigvalsh(state)
    if eig.min() < -1.e-12:
        raise AssertionError('nonpositive state')
    t = np.maximum(eig, 0.)
    return -xlogy(t, t).sum()


def negativity(state):
    pt = state.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return -np.minimum(np.linalg.eigvalsh(pt), 0.).sum()


def density(q):
    a, b = q / (1+q), 1 / (1+q)
    return a, b, a-b, a*b, np.diag([a, b])


L = np.array([[0., 0.], [1., 0.]])
A = np.kron(L, L)
B = np.kron(L, L.T)
Z = np.diag([1., 0., 0., -1.])
pauli = [A + A.T, 1j*(A - A.T), Z]
parity = np.diag([1., -1., -1., 1.])


def km_gram(pop, ops):
    # Direct imaginary-time integration at 32 quadrature nodes.
    grid, weights = roots_legendre(32)
    out = np.zeros((len(ops), len(ops)), complex)
    for t, w in zip((grid+1)/2, weights/2):
        kernel = np.outer(pop**t, pop**(1-t))
        for i, x in enumerate(ops):
            for j, y in enumerate(ops):
                out[i, j] += w*np.sum(kernel*x.conj()*y)
    return out


def arrows():
    rows = []
    first, second = pauli[:2]
    check(first@second - second@first, 2j*Z)
    bank = [np.kron(L, np.eye(2)), np.kron(np.eye(2), L)]
    screen = [np.diag([1., -1.]), L+L.T, np.eye(2)]
    ops = []
    for f in screen:
        raised = sum(f[i, j]*np.kron(x, y) for i, x in enumerate(bank)
                     for j, y in enumerate(bank)) / np.sqrt(2)
        ops.append(raised + raised.T)
    for q in (1.5, 2, 3, 5, 11):
        a, b, delta, w, rho = density(q)
        beta = np.log(q)
        g = km_gram(power(rho, 2).diagonal(), [B+B.T, first, second])
        check(g, np.diag([2*w, delta/beta, delta/beta]))
        check(g[1, 1]/g[0, 0], np.sinh(beta)/beta)
        check(km_gram(power(rho, 4).diagonal(), ops), delta/beta*np.eye(3))
        for k in (0., .75*w):
            state = np.diag([a*a+k, w-k, w-k, b*b+k]) + w/2*first
            check(np.trace(state.reshape(2, 2, 2, 2), axis1=1, axis2=3), rho)
            check(np.trace(state@A), w/2)
            check(np.trace(state@Z), delta)
            check(negativity(state), max(0, k-w/2))
        rows.append([q, delta, *np.diag(g).real, np.sinh(beta)/beta,
                     np.cosh(beta), 2*beta/delta])
    save('arrows', 'q delta trace plus cross km_ratio variance_ratio cost_slope', rows)
    print('Five modular blocks and five independent screen Gram matrices passed.')


def signed_response():
    # No fitted coefficient. Form the commutator in the full 16-state space.
    rows = []
    phases = np.linspace(0., 2*np.pi, 16, endpoint=False)
    axes = np.pi*np.arange(8)/8
    I = np.eye(4)

    def pair(theta):
        v = L*np.exp(1j*theta) + L.T*np.exp(-1j*theta)
        return np.kron(v, v)

    for q in (1.5, 2, 3, 5):
        _, _, delta, _, rho = density(q)
        population = power(rho, 4).diagonal()
        for weight in (0., .25, .5, 1.):
            source = np.array([np.sqrt(weight)*np.kron(pair(t), I)
                               + np.sqrt(1-weight)*np.kron(I, pair(-t)) for t in axes])
            diff = axes[:, None]-axes[None, :]
            blocks = []
            for phase in phases:
                t = (phase+2*np.pi)/(2*np.log(q))
                mod = np.exp(1j*t*np.log(population))
                moved = source * np.outer(mod, mod.conj())
                # -i Tr(rho [moved, source]) from Hermiticity.
                response = 2*np.imag(np.einsum('i,aij,bji->ab', population, moved, source))
                expected = 2*delta*(np.sin(phase)*np.cos(2*diff)
                                    -(2*weight-1)*np.cos(phase)*np.sin(2*diff))
                check(response, expected)
                if weight == .5:
                    check(response[0, 4], -response[0, 0])
                    check(response, response.T)
                blocks.append(response)
            first = np.einsum('t,tab->ab', np.exp(1j*phases), blocks)/len(phases)
            sv = np.linalg.svd(first, compute_uv=False)/(len(axes)*delta)
            check(sv, sorted([weight, 1-weight], reverse=True)+[0.]*6)
            rows.append([q, weight, sv[0], sv[1], blocks[4][0, 0], blocks[4][0, 4]])
    save('signed', 'q bank_weight first_fraction second_fraction parallel orthogonal', rows)
    print('256 four-copy response matrices passed the angular and frequency tests.')


def rotate(r):
    out = np.eye(4)
    out[0, 0] = out[3, 3] = np.cos(r)
    out[3, 0], out[0, 3] = np.sin(r), -np.sin(r)
    return out


def orbit():
    rows = []
    for q in (2, 3, 5):
        a, b, delta, w, rho = density(q)
        ref = power(rho, 2)
        for r in np.linspace(0, np.pi/4, 121):
            u = rotate(r)
            state = u@ref@u.T
            e = (delta-np.trace(state@Z))/2
            s = np.trace(state@A)
            check(e, delta*np.sin(r)**2)
            check(s*s, e*(delta-e))
            neg = negativity(state)
            check(neg, max(0, s-w))
            cost = np.trace((ref-state)@np.diag(np.log(ref.diagonal())))
            check(cost, 2*np.log(q)*e)
            margin = np.diag([a-e, b+e])
            info = 2*entropy(margin)-entropy(state)
            rows.append([q, r, 2*s/delta, s, e, cost, info, neg])
    save('orbit', 'q angle normalized_signal signal occupation cost information negativity', rows)
    print('363 rotations passed the energy and partial transpose checks.')
    return rows


def collective():
    rng = np.random.default_rng(61240)
    rows = []
    for q in (2, 3):
        _, _, delta, _, rho = density(q)
        ref = power(rho, 2)
        for n in (1, 2, 3):
            size = 4**n
            probes = []
            for c in pauli:
                probes.append(sum(np.kron(np.eye(4**j), np.kron(c, np.eye(4**(n-1-j))))
                                  for j in range(n))/n)
            for _ in range(24):
                unitary, _ = np.linalg.qr(rng.normal(size=(size, size)) +
                                           1j*rng.normal(size=(size, size)))
                state = unitary@power(ref, n)@unitary.conj().T
                m = np.array([np.trace(state@p).real for p in probes])
                radius = np.linalg.norm(m)
                e = (delta-m[2])/2
                s = np.linalg.norm(m[:2])/2
                direction = sum(x*c for x, c in zip(m/radius, pauli))
                vals, vec = np.linalg.eigh(direction)
                tilted = (vec*np.exp(np.log(q)*vals))@vec.conj().T
                tilted /= np.trace(tilted)
                eig, basis = np.linalg.eigh(power(tilted, n))
                log_tilted = (basis*np.log(eig))@basis.conj().T
                divergence = -entropy(state)-np.trace(state@log_tilted).real
                check(divergence/n, np.log(q)*(delta-radius))
                if e*(delta-e) < s*s-1.e-12:
                    raise AssertionError('energy below bound')
                rows.append([q, n, e, s, radius, divergence/n])
    save('collective', 'q pairs occupation signal radius relative_entropy_per_pair', rows)
    print('144 collective unitary tests passed the exact entropy identity.')


def controlled():
    rows = []
    for q in (2, 3, 5):
        _, _, delta, _, rho = density(q)
        for n in (1, 2, 3, 4, 8, 16, 32, 64):
            t = (1 + delta**(2*n-2))/2
            e, s = t*delta*.36, t*delta*.48
            if n <= 4:
                proj = (np.eye(4**n)+power(parity, n))/2
                u = proj@power(rotate(np.arctan(.75)), n)+np.eye(4**n)-proj
                state = (u*power(rho, 2*n).diagonal())@u.T
                reduced = np.trace(state.reshape(4, -1, 4, 4**(n-1)), axis1=1, axis2=3)
                check(np.trace(reduced@A), s)
                check(np.trace(reduced@Z), delta-2*e)
            emin = (delta-np.sqrt(delta**2-4*s*s))/2
            if n > 1 and e <= emin:
                raise AssertionError('missing excess')
            rows.append([q, n, t, s, e, emin, e/emin])
    save('parity', 'q pairs rotation_probability signal occupation minimum ratio', rows)
    print('Controlled rotations agree with full matrices through four pairs.')


def cut_data():
    bell = np.array([1., 0., 0., 1.])/np.sqrt(2)
    z = np.diag([1., -1.])

    def classical(c):
        return (np.eye(4) + c*np.kron(z, z))/4

    def isotropic(t):
        return (1-t)*np.eye(4)/4 + t*np.outer(bell, bell)

    def info(state):
        return np.log(4)-entropy(state)

    def invert(fn, target):
        return brentq(lambda x: info(fn(x))-target, 0., 1.)

    check(info(isotropic(1/3)), .5*np.log(4/3))
    m = 16
    theta = np.arange(m)*2*np.pi/m
    projection = np.eye(m)-np.ones((m, m))/m
    rows = []
    for ell in (2, 4):
        for eps in (.5, 1.):
            table = .32*(1+eps*np.cos(ell*np.subtract.outer(theta, theta)))
            check(table.mean(axis=0), .32)
            check(table.mean(axis=1), .32)
            block = projection@table@projection/m
            check(np.linalg.eigvalsh(block), [0.]*(m-2)+[.16*eps]*2)
            for j, target in enumerate(table[0]):
                c = invert(classical, target)
                t = invert(isotropic, target)
                check(info(isotropic(t)), info(classical(c)))
                check(negativity(classical(c)), 0.)
                check(negativity(isotropic(t)), max(0., (3*t-1)/4))
                for state in (classical(c), isotropic(t)):
                    for ax in (0, 1):
                        check(np.trace(state.reshape(2, 2, 2, 2), axis1=ax,
                                       axis2=ax+2), np.eye(2)/2)
                if eps == .5 and negativity(isotropic(t)) < 1.e-6:
                    raise AssertionError('edge should be entangled')
                rows.append([ell, eps, j, target, c, t, negativity(isotropic(t))])
    save('edges', 'harmonic contrast index information c t entangled_family_negativity', rows)
    print('Classical and isotropic edges match on four 16-direction tables.')

    def reduce_state(state, keep):
        perm = keep + [j for j in range(4) if j not in keep]
        v = state.reshape([2]*8).transpose(perm+[j+4 for j in perm])
        size = 2**len(keep)
        return np.trace(v.reshape(size, -1, size, 16//size), axis1=1, axis2=3)

    rng = np.random.default_rng(6422)
    mixed = []
    for i in range(100):
        root = rng.normal(size=(16, 16))+1j*rng.normal(size=(16, 16))
        state = root@root.conj().T
        state /= np.trace(state)

        def ent(keep):
            return entropy(reduce_state(state, keep))

        def mutual(left, right):
            return ent(left)+ent(right)-ent(left+right)

        aa, bb = [[0, 1], [0]], [[2, 3], [2]]
        values = [mutual(x, y) for x in aa for y in bb]
        loss = np.dot(values, [1, -1, -1, 1])
        cmi = ent([0, 1, 2])+ent([0, 2, 3])-ent([0, 2])-entropy(state)
        check(loss, cmi)
        if loss < -1.e-12:
            raise AssertionError('negative mixed loss')
        mixed.append([i, *values, loss, cmi])
    save('cuts', 'sample I00 I01 I10 I11 mixed_loss conditional_information', mixed)
    print('100 four-partite examples passed the mixed information test.')


def transport():
    # One amplitude per vertex on finite circles with invariant jump rates.
    # The radial coordinate allows nonconstant amplitudes and phases.
    rng = np.random.default_rng(290)
    m = 96
    angles = 2*np.pi*np.arange(m)/m
    rows = []
    for trial in range(20):
        amp = rng.normal(size=(7, 1))+1j*rng.normal(size=(7, 1))
        amp /= np.sqrt(np.mean(abs(amp)**2))
        f = amp*np.exp(2j*angles)
        w = rng.uniform(.05, 2., (7, 1))
        potential = rng.uniform(0., .1, (7, 1))

        def energy(x):
            jump = sum(np.mean(w*abs(x-np.roll(x, shift, (0, 1)))**2)
                       for shift in ((0, 1), (1, 0), (2, 3)))
            return jump + np.mean(potential*abs(x)**2)

        initial = energy(f)
        modes = []
        for k in (0, 1, 2, 3, 4):
            mode = abs(f)*np.exp(1j*k*np.angle(f))
            modes.append(mode.ravel()/np.sqrt(f.size))
            test = energy(mode)
            if test > initial*max(1, k*k)+1.e-11:
                raise AssertionError('harmonic bound failed')
            rows.append([trial, 2*k, test, initial, max(1, k*k)])
        h = np.array(modes)
        check(h@h.conj().T, np.eye(5))
    save('transport', 'sample weight energy shear_energy bound_factor', rows)
    print('20 positive jump forms passed the scalar and higher harmonic bounds.')


def free_pair():
    rng = np.random.default_rng(184)
    radius = np.sqrt(rng.uniform(size=(2, 80000)))
    momenta = radius*np.exp(2j*np.pi*rng.uniform(size=radius.shape))
    k1, k2 = momenta
    rows = []
    for x in (.1, .25, .5, .75, .9):
        # Compare the sampling diagnostic with an exact disk intersection integral.
        mass = abs(k1)**2/x + abs(k2)**2/(1-x) - abs(k1+k2)**2
        check(mass, abs((1-x)*k1-x*k2)**2/(x*(1-x)))
        for s in (.001, .01, .1, .5):
            a, b = (1-x)/x, np.sqrt(s*(1-x)/x)

            def overlap(r):
                d = r*a
                if d >= 1+b:
                    return 0.
                if d <= abs(1-b):
                    return min(1., b**2)
                p = np.arccos(np.clip((d*d+1-b*b)/(2*d), -1., 1.))
                q = np.arccos(np.clip((d*d+b*b-1)/(2*d*b), -1., 1.))
                return (p+b*b*q-d*np.sin(p))/np.pi

            points = [r for r in (abs(1-b)/a, (1+b)/a) if 0 < r < 1.]
            prob = quad(lambda r: 2*r*overlap(r), 0., 1., points=points,
                        epsabs=2.e-12, epsrel=1.e-10)[0]
            bound = s*min(a, 1/a)
            if prob > bound+2.e-10:
                raise AssertionError('phase space bound failed')
            rows.append([x, s, prob, np.mean(mass <= s), bound])
    save('free', 'fraction mass_squared disk_probability sample_fraction upper_bound', rows)
    print('20 free-pair phase-space integrals passed the concentration bound.')


def poles():
    rows = []
    u, w = roots_legendre(90)
    u, w = (u+1)/2, w/2
    for k in (1, 2, 4):
        v = np.sqrt((2*k+1)*w)*u**k
        check(v@v, 1.)
        f0 = (2*k+1)/(2*k)
        critical = 1/f0
        check(v@(v/u), f0)
        eig, basis = np.linalg.eigh(np.diag(u)-critical*np.outer(v, v))
        check(eig[0], 0.)
        check((basis[:, 0]@v)**2, 1-1/(4*k*k))
        if np.linalg.eigvalsh(np.diag(u)-1.01*critical*np.outer(v, v))[0] >= 0:
            raise AssertionError('supercritical direction should be unstable')
        for ratio in (0., .95, 1.):
            c = ratio*critical
            for z in np.geomspace(1.e-8, 1., 81):
                # Evaluate (F(0)-F(z))/z analytically, avoiding cancellation in 1-cF.
                integral = np.log1p(1/z)
                for j in range(1, 2*k):
                    integral = 1/j - z*integral
                slope = (2*k+1)*integral
                fz = f0-z*slope
                response = fz/((1-ratio)/z+c*slope)
                if z >= .01:
                    direct = z*v@np.linalg.solve(np.diag(z+u)-c*np.outer(v, v), v)
                    check(response, direct, 1.e-9)
                if z == 1.e-8:
                    check(response, (1-1/(4*k*k)) if ratio == 1 else 0., 1.e-6)
                rows.append([k, ratio, z, response])
    save('poles', 'radial_power coupling_ratio positive_probe scaled_resolvent', rows)
    print('Three thresholds, zero-mode overlaps and 729 resolvent values checked.')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    arrows()
    signed_response()
    rotations = orbit()
    collective()
    controlled()
    cut_data()
    transport()
    free_pair()
    spectra = poles()
    if args.plot:
        from figures import draw
        draw(rotations, spectra)
    print('All finite checks passed. A physical identification remains open.')
