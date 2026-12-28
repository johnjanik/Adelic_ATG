"""Finite tests for BHI-07. Run with Python 3.10+ and NumPy."""
from itertools import combinations, product
from math import comb, log, pi, sin, cos
from functools import reduce
import unittest
import numpy as np

import sufficiency as s

I = np.eye(2)
Z = np.diag([1, -1])
X = np.array([[0., 1], [1, 0]])
Y = np.array([[0., -1j], [1j, 0.]])
PAULI = np.array([X, Y, Z])
RNG = np.random.default_rng(7207)


def kron(*factors):
    return reduce(np.kron, factors)


def words(q, m):
    return [x for x in product([0, 1], repeat=q) if sum(x) == m]


def ids(w):
    return [int("".join(map(str, x)), 2) for x in w]


def weight(n):
    m, q = s.sizes(n)
    w = words(q, m)
    return w, ids(w)


def ent(a):
    ev = np.linalg.eigvalsh(a)
    pos = ev[ev > 1e-14]
    return -pos @ np.log(pos)


def arrow(w, i, j):
    L = np.zeros((len(w),)*2)
    for z, x in enumerate(w):
        if not x[i] and x[j]:
            y = list(x)
            y[i], y[j] = 1, 0
            L[w.index(tuple(y)), z] = 1.
    return L


def reversal(w):
    flips = []
    for i in range(len(w[0])):
        k = np.zeros((len(w),)*2)
        for j, x in enumerate(w):
            if x[i]:
                y = tuple(int(l == i or not bit) for l, bit in enumerate(x))
                k[w.index(y), j] = 1
        flips.append(k)
    return lambda t: sum(k @ t @ k for k in flips)/sum(w[0])


class Arithmetic(unittest.TestCase):
    def test_shell_normalizer(self):
        for j in range(2, 17):
            a, tail = s.shell_sum(j)
            self.assertLessEqual(abs(a-s.V0), tail+1e-15)
        self.assertLess(s.TAIL, 1e-28)
        self.assertAlmostEqual(s.GAMMA, .11481695272205768)

    def test_pointer_and_original_expectation(self):
        # Odd residues act transitively, and multiplication is a permutation.
        classes = (1, 3, 5, 7)
        signs = np.array([[1-2*int(x*y % 8 == 1) for y in classes] for x in classes])
        np.testing.assert_allclose(signs.mean(axis=1), .5)
        for n in (4, 6):
            w, _ = weight(n)
            p = np.array(list(product(signs[0], repeat=n-1)))
            phase = np.prod(p[:, None, :]**np.array(w)[None, :, :], axis=2)
            mult = phase.T @ phase / len(p)
            dist = np.count_nonzero(np.array(w)[:, None] != np.array(w), axis=2)
            np.testing.assert_allclose(mult, .5**dist)
            L = arrow(w, 0, 1)
            np.testing.assert_allclose(mult*L, .25*L)
            np.testing.assert_allclose(mult*mult*L, L/16)

    def test_product_and_spectrum(self):
        for n in [4, 6, 8, 10]:
            w, idx = weight(n)
            for g in [0., .5, 1.]:
                single = np.diag([2/3, 1/3])+s.GAMMA*g*np.sqrt(2)/3*X
                part = kron(*([single]*(n-1)))[np.ix_(idx, idx)]
                part /= part.trace()
                dist = np.count_nonzero(np.array(w)[:, None] != np.array(w), axis=2)
                np.testing.assert_allclose(part*len(w), (s.GAMMA*g)**dist)
                z = s.LAM*g**2
                values = [v for mult, v in s.spectrum(n, z) for _ in range(mult)]
                np.testing.assert_allclose(np.linalg.eigvalsh(part)*len(w), sorted(values))
                self.assertAlmostEqual(log(len(w))-ent(part), s.information(n, z))

    def test_two_copies_and_quarter_period(self):
        for n in (4, 6, 8):
            w, idx = weight(n)
            L = arrow(w, 0, 1)
            rho = np.diag([2/3, 1/3])
            for spin, z in ((X, 1), (Y, 1j)):
                mat = [rho+s.GAMMA*np.sqrt(2)/3*t for t in [spin, X]]
                for count in (1, 2):
                    full = kron(*(mat[:count]+[rho]*(n-1-count)))
                    part = full[np.ix_(idx, idx)]
                    pred = np.eye(len(w))+(count-1)*s.LAM*(z*L+z.conjugate()*L.T)
                    np.testing.assert_allclose(part/part.trace()*len(w), pred)

    def test_real_gap_and_form_order(self):
        for n in [4, 6, 8]:
            w, _ = weight(n)
            m = n//2
            dim = len(w)**2
            a = np.zeros((dim, dim))
            b = np.zeros_like(a)
            for i, j in combinations(range(n-1), 2):
                L = arrow(w, i, j)
                both = np.kron(L, L)
                a += both+both.T
                b += np.kron(L+L.T, L+L.T)
            G, H = [np.eye(dim)-M/(m*(m-1)) for M in (a, b)]
            self.assertAlmostEqual(np.linalg.eigvalsh(G)[1], 2/m)
            self.assertAlmostEqual(np.linalg.eigvalsh(H)[1], 1/m)
            for M in (H-G/m, 2*G-H):
                self.assertGreater(np.linalg.eigvalsh(M)[0], -1e-9)

    def test_partial_flips_entropy(self):
        for n in (4, 6, 8):
            w, _ = weight(n)
            C = reversal(w)
            Id = np.eye(len(w))
            np.testing.assert_allclose(C(Id), Id)
            for i, j in combinations(range(n-1), 2):
                L = arrow(w, i, j)
                np.testing.assert_allclose(C(L), (1-2/n)*L.T)
            for p in (0., .1, 2/n, .83, 1.):
                a = s.reversal(n, p)
                losses = []
                for h, z in ((L+L.T, a["x"]), (1j*(L-L.T), a["y"])):
                    t = (Id+s.LAM*h)/len(w)
                    out = (1-p)*t+p*C(t)
                    losses.append(ent(out)-ent(t))
                    self.assertAlmostEqual(losses[-1], s.pair_loss(n, z))
                self.assertAlmostEqual(losses[0], a["loss_x"])
                self.assertAlmostEqual(np.mean(losses), a["loss_xy"])

    def test_jensen_for_moving_nonsymmetric_channel(self):
        for n in (4, 6, 8):
            m = n//2
            w, _ = weight(n)
            d = len(w)
            U, V = [np.linalg.qr(RNG.normal(size=(d, d))+1j*RNG.normal(size=(d, d)))[0]
                    for _ in range(2)]
            T = lambda B: .8*U@B@U.conj().T+.2*V@B@V.conj().T
            tot, arrows = 0, 0
            for i, j in combinations(range(n-1), 2):
                L = arrow(w, i, j)
                arrows += 2*np.linalg.norm(T(L))**2/d
                for h in (L+L.T, 1j*(L-L.T)):
                    t = (np.eye(d)+s.LAM*h)/d
                    b = ent(T(t))-ent(t)
                    u = (np.linalg.norm(h)**2-np.linalg.norm(T(h))**2)/d
                    self.assertLessEqual(s.LAM**2*u/(2*(1+s.LAM)), b+1e-13)
                    self.assertLessEqual(b, s.LAM**2*u/(2*(1-s.LAM))+1e-13)
                    tot += u/2
            self.assertAlmostEqual(tot+arrows, m*(m-1))

    def test_replicated_bound_and_rate(self):
        for g in (0., .5, .7, .99, 1.):
            rate = (s.phi(s.GAMMA)-s.phi(s.GAMMA*g))/2
            series = sum(s.LAM**j*(1-g**(2*j))/(2*j*(2*j-1)) for j in range(1, 24))
            self.assertAlmostEqual(rate, series)
            for n in (4, 8, 32, 128, 256):
                a = s.replicated(n, g)
                self.assertGreaterEqual(a["total"]+1e-13, a["floor"])
            if g == .5:
                self.assertAlmostEqual(s.replicated(32, g)["total"], .017376807564903)
                self.assertAlmostEqual(rate, .00495725277548697)

    def test_moment_condition(self):
        v = np.array([0., .35, .73, 1.])
        prob = np.array([.07, .25, .36, .32])
        for a, b in product(range(6), repeat=2):
            f = sum((-1)**j*comb(b, j)*(prob @ v**(a+j)) for j in range(b+1))
            self.assertAlmostEqual(f, prob @ (v**a*(1-v)**b))
            self.assertGreaterEqual(f, -1e-12)


def meter(equatorial=False):
    r = RNG.normal(size=(2, 3))
    if equatorial:
        r[:, 2] = 0
    r /= np.linalg.norm(r, axis=1)[:, None]
    mu = np.array([.17, .33, .17, .33])
    return mu, np.vstack((r, -r))


def observable(meters, f):
    mats = [mu[:, None, None]*(I+np.einsum("za,aij->zij", b, PAULI))
            for mu, b in meters]
    return sum(t*kron(*(M[i] for i, M in zip(word, mats)))
               for t, word in zip(f, product(range(4), repeat=len(mats))))


def kernel(meter_i, h):
    mu, b = meter_i
    k = pi/2-h
    r = np.array([[cos(k), -sin(k)], [sin(k), cos(k)]])
    p = np.column_stack([np.ones(len(mu)), b[:, 2], b[:, :2]])*np.sqrt(mu[:, None])
    M = np.zeros((4, 4), dtype=complex)
    M[:2, :2] = np.array([[cos(h), 1j*sin(h)], [1j*sin(h), cos(h)]])
    M[2:, 2:] = r
    return p @ M @ p.T


class Readings(unittest.TestCase):
    def test_integral(self):
        n = 4
        idx = ids(words(n, n//2))
        spins = np.array([n-2*sum(x) for x in product(range(2), repeat=n)])
        t = pi/4
        for _ in range(4):
            meters = [meter() for _ in range(n)]
            f = RNG.choice([-1., 1.], 4**n)
            a = observable(meters, f)
            v = f*np.sqrt(kron(*(mu for mu, _ in meters)))
            samples = []
            for h in np.linspace(-pi/4, 3*pi/4, 11, endpoint=False):
                M = kron(*(kernel(mi, h) for mi in meters))
                samples.append(v @ M @ v)
                direct = np.trace(np.diag(np.exp(1j*(h-t)*spins)) @ a @
                                  np.diag(np.exp(1j*t*spins)) @ a)/2**n
                self.assertAlmostEqual(samples[-1], direct)
            target = (a @ np.diag(np.exp(1j*t*spins)) @ a)[idx, idx].mean()
            self.assertAlmostEqual(np.mean(samples)*2**n/len(idx), target)

    def test_zero_peak_nonprojective(self):
        mi = (np.ones(4)/4, np.array([[1, 0, 0], [-1, 0, 0],
                                      [0, 1, 0], [0, -1, 0]]))
        vals = np.linalg.svd(kernel(mi, 0.), compute_uv=False)
        np.testing.assert_allclose(vals, [1, .5, .5, 0], atol=1e-14)

    def test_equatorial_inequality(self):
        idx = ids(words(4, 2))
        for r in range(8):
            meters = [meter(equatorial=True) for _ in range(4)]
            f = RNG.choice([-1., 1.], 4**4)
            h = observable(meters, f)[np.ix_(idx, idx)]
            beta = h.diagonal().mean().real
            u = np.mean(abs(np.fliplr(h).diagonal())**2)
            value = np.linalg.norm(h)**2/len(h)
            self.assertLessEqual(value, (2+u+beta**2)/3+1e-12)
        for n in range(4, 102, 2):
            for i in range(1, n//2):
                self.assertLessEqual(comb(2*i, i)*comb(n-2*i, n//2-i)*(n-1),
                                     (n//2)*comb(n, n//2))

    def test_ideal_parity_saturates(self):
        n = 6
        phases = RNG.uniform(-pi, pi, n)
        f = kron(*([np.array([1., -1.])/np.sqrt(2)]*n))
        meters = [(np.ones(2)/2, np.outer([1., -1.], [cos(t), sin(t), 0.]))
                  for t in phases]
        for h in np.linspace(-pi/4, 3*pi/4, 12):
            v = f @ kron(*(kernel(mi, h) for mi in meters)) @ f
            self.assertAlmostEqual(v, sin(h)**n)

    def test_balanced_meter_law(self):
        meters = [meter() for _ in range(4)]
        mu = kron(*(a for a, b in meters))
        density = np.mean([kron(*(1+(-1)**c*b[:, 2] for c, (_, b) in zip(w, meters)))
                           for w in words(4, 2)], axis=0)
        cap = max(a @ (b[:, 2]**2) for a, b in meters)
        self.assertAlmostEqual(mu @ density, 1.)
        self.assertLessEqual(mu @ ((density-1)**2), cap**2/(1-cap**2))


class Controls(unittest.TestCase):
    def test_circuits(self):
        for minimal, visits in [(True, 89), (False, 24)]:
            schedules = set()
            for word in product([0, 1], repeat=4):
                if sum(word) not in (1, 2, 3):
                    continue
                out, charge, f, b, sign, schedule, wires = s.four(word, minimal)
                schedules.add(schedule)
                self.assertEqual(len(schedule), visits)
                self.assertEqual((charge, f, b), (0, 0, 0))
                self.assertEqual(sign, -1 if sum(word) == 2 else 1)
                self.assertEqual(out, tuple(1-c for c in word) if sign == -1 else word)
                # Local current equations for each visited vertex.
                for t, i in enumerate(schedule):
                    left = sum(v for (_, a, z), v in wires.items() if z == t)
                    right = sum(v for (_, a, z), v in wires.items() if a == t)
                    if i not in schedule[:t]:
                        left += word[i]
                    if i not in schedule[t+1:]:
                        right += out[i]
                    self.assertEqual(left, right)
            self.assertEqual(len(schedules), 1)

    def test_determining_sets(self):
        for case, count, total in ((True, 173, 208), (False, 43, 32)):
            supports = s.wire_supports(case)
            self.assertEqual(len(supports), count)
            self.assertEqual(sum(supports.values()), total)
            self.assertGreaterEqual(total, 4**2/(4*(1+1)))

    def test_cycle(self):
        for bits in product([0, 1], repeat=3):
            gate = s.gate(*(p if b else s.ID for b, p in zip(bits, (s.A, s.B, s.C))))
            self.assertEqual(sum(i != x for i, x in enumerate(gate)), 3*all(bits))

    def test_recursion(self):
        for d in range(1, 9):
            for bits in product([0, 1], repeat=d):
                target, calls = s.conjunction(bits)
                self.assertEqual(target, s.A if all(bits) else s.ID)
                self.assertEqual(calls, s.trees(d)[2])
        self.assertEqual(s.tree(5), (41, 848))
        for d in range(1, 501):
            h, slots, new, old = s.trees(d)
            self.assertGreaterEqual(slots, d)
            self.assertLess(new, 9*d**s.ALPHA)
            self.assertGreaterEqual(old, d**2)

    def test_compiled_prefixes(self):
        for n in (4, 6, 8):
            for word in words(n, n//2):
                x = list(word)
                for t in range(n-1, 0, -1):
                    for i in range(t):
                        checks = [2*sum(x[j:i]) >= i-j for j in range(i)]
                        checks += [2*sum(x[i+1:j]) <= j-i-1 for j in range(i+2, t+1)]
                        if not checks or s.conjunction(checks)[0] == s.A:
                            x[i], x[t] = x[t], x[i]
                self.assertEqual(x, [1-bit for bit in word])


if __name__ == "__main__":
    unittest.main()
