"""Finite checks for BHI-06. Uses NumPy, no external data or services."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, sqrt
import csv
from pathlib import Path
import unittest

import numpy as np
import reference as r


def close(x, y, tol=1e-9):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def words(n):
    return [x for x in range(2**n) if 2*x.bit_count() == n]


def code(n, sign):
    z = [x for x in words(n) if x < 2**(n-1)]
    isom = np.eye(2**n)[:, z]
    return (isom+sign*isom[::-1])/sqrt(2)


def best(tau, bits, i):
    # Sum of squared nuclear norms of the two blocks of rows.
    return sum(np.linalg.svd(tau[bits[:, i] == z], compute_uv=False).sum()**2
               for z in (0, 1))


def kraus(n, sign):
    for i in range(2**(n-1)):
        x = np.eye(2**n)[i]
        if i.bit_count()*2 == n:
            v = x+sign*x[::-1]
            yield np.outer(v, v)/2
        else:
            yield np.diag(x+x[::-1])/2
            yield np.diag(x)/2
            yield np.diag(x[::-1])/2


def coefficients(n, sign):
    # Actual entries of the channel, generated independently from the pattern rule.
    entries = {}
    for K in kraus(n, sign):
        for (y, x), (yp, xp) in product(np.argwhere(K), repeat=2):
            key = tuple(map(int, (x, xp, y, yp)))
            entries[key] = entries.get(key, 0)+K[y, x]*K[yp, xp]
    return {k: v for k, v in entries.items() if v}


def cut_rank(n, channel):
    # Compress each half using its three local bit differences and input weight.
    m = n//2
    h = 2**m-1
    def label(indices):
        x, xp, y, yp = indices
        pattern = (4*(xp^x)+2*(y^x)+(yp^x))//h
        return pattern*(m+1)+x.bit_count()
    a = np.zeros((8*(m+1),)*2)
    for indices, val in channel.items():
        u = label(tuple(k >> m for k in indices))
        v = label(tuple(k & h for k in indices))
        assert a[u, v] in (0, val)
        a[u, v] = val
    return np.linalg.matrix_rank(a)


def balanced_transfers(m, r0):
    # Directly count local populations in the four joint bit categories.
    mix, coherent = set(), {(0, 0)}
    for j in range(m+1):
        h = m-2*j
        coherent.update([(h, 0), (0, h), (h, h), (h, -h)])
    for a, b, c in product(range(m-r0+1), range(r0+1), range(r0+1)):
        d = m-a-b-c
        if not 0 <= d <= m-r0:
            continue
        x, y = c+d, b+d
        for j, k in product((x, m-x), (y, m-y)):
            h = k-j
            mix.update([(h, h), (h, -h), (h, k-(m-j))])
            coherent.add((m-2*j, m-2*k))
    return mix, coherent


class Checks(unittest.TestCase):
    def test_local_comparison(self):
        line = np.array([1., .5, .5, 1.])
        for k in range(1, 6):
            vec = np.array([1.])
            for _ in range(k):
                vec = np.kron(vec, line)
            close(vec*(1/vec), 1)
            self.assertTrue(all(np.floor(vec*2**k) == vec*2**k))
            self.assertLessEqual((1/vec).max(), 2**k)
        close(np.linalg.eigvalsh((.5/line).reshape(2, 2)), [-.5, 1.5])

    def test_noise(self):
        for n in (4, 6):
            for sign in (-1, 1):
                W = code(n, sign)
                h, d = 2**(n-1), W.shape[1]
                # Purification and trace of the first site.
                psi = W.reshape(2, h*d)/sqrt(d)
                sigma = psi.T@psi
                marginal = np.trace(sigma.reshape(h, d, h, d), axis1=1, axis2=3)
                close(marginal, np.diag(np.diag(marginal)))
                target = np.eye(d).reshape(-1)/sqrt(d)
                for g in (0., .5, .92, 1.):
                    K = np.array([[g**((x^y).bit_count()) for x in range(h)]
                                  for y in range(h)])
                    degraded = sigma*np.kron(K, np.ones((d, d)))
                    out = np.zeros((d*d,)*2)
                    for L in (W[:h], W[h:]):
                        undo = np.kron(sqrt(2)*L.T, np.eye(d))
                        out += undo@degraded@undo.T
                    close(target@out@target, r.fidelity(n, g))
                    close(np.trace(out), 1)
        self.assertEqual(r.fidelity(4), Q(1, 2))
        self.assertAlmostEqual(float(r.fidelity(32)), .0001435036239918749)

    def test_distances(self):
        for n in range(4, 16, 2):
            Z = [x for x in words(n) if x < 2**(n-1)]
            for g in (Q(1, 2), Q(3, 4)):
                for z in Z[:4]:
                    close(float(sum(g**((z^q).bit_count()) for q in Z)/len(Z)),
                          float(r.fidelity(n, g)))
        for n in (8, 32, 64, 128):
            self.assertLess(r.fidelity(n), n*Q(3, 4)**(n-1))

    def test_pure_witness(self):
        rng = np.random.default_rng(316)
        for d in (3, 7, 12):
            for k in (1, 2, 5):
                v = rng.normal(size=(d, k))+1j*rng.normal(size=(d, k))
                v /= np.linalg.norm(v, axis=1)[:, None]
                gram = v@v.conj().T
                close(gram.sum()/d**2, sum(abs(np.trace(np.diag(w))/d)**2 for w in v.T))
                self.assertEqual(np.linalg.matrix_rank(gram) == 1, k == 1)

    def test_stability(self):
        rng = np.random.default_rng(181)
        for n in (4, 6):
            Z = words(n)
            bits = np.array([[x >> i & 1 for i in range(n)] for x in Z])
            D = len(Z)
            for case in range(13):
                A = rng.normal(size=(2**n,)*2)+1j*rng.normal(size=(2**n,)*2)
                A += A.conj().T
                A /= np.linalg.norm(A, 2)
                if case == 0:
                    A *= 0
                    A += np.eye(2**n)*.9
                elif case < 5:
                    g = (case-1)/3
                    A = np.eye(2**n)*(1-g)*.3
                    A[Z, Z[::-1]] += g
                H = A[np.ix_(Z, Z)]
                V = np.linalg.norm(H)**2/D
                beta = np.trace(H).real/D
                U = np.mean(abs(np.diag(H[:, ::-1]))**2)
                vsum = 0
                for i in range(n):
                    F, var = 0., 0.
                    for s in (1, -1):
                        B = (np.eye(D)+s*H)/2
                        p = np.trace(B).real/D
                        F += p*best(B/(p*D), bits, i)
                    for z in (0, 1):
                        J = H[np.ix_(bits[:, i] == z, bits[:, i] == z)]
                        var += np.var(np.linalg.eigvalsh(J))/2
                    vsum += var
                    self.assertLessEqual(var, 8*(1-beta**2)*(1-F)+1e-8)
                    self.assertLessEqual(abs(beta), 2*(1-F)+1e-8)
                    self.assertLessEqual(1-V, 2*(1-beta**2)*(1-F)+1e-8)
                    errors = []
                    for t in (.5, 1/3):
                        rho = np.array([t**x.bit_count()*(1-t)**(n-x.bit_count())
                                        for x in range(2**n)])
                        alpha = np.diag(A)@rho
                        signed = (A-alpha*np.eye(len(A)))*np.sqrt(np.outer(rho, rho))
                        u = [x for x in range(2**n) if not x&(1 << i)]
                        v = [x+(1 << i) for x in u]
                        part = signed[np.ix_(u, u)]+signed[np.ix_(v, v)]
                        errors.append(np.linalg.norm(part, 'nuc')/rho[Z].sum())
                    self.assertLessEqual(var, 4*sum(errors)+1e-8)
                self.assertLessEqual(2*(V-U-beta**2), vsum+1e-8)

    def test_arrows(self):
        rng = np.random.default_rng(461)
        for m in (2, 3, 4):
            q = 2*m-1
            a = m*(m-1)
            labels = [x for x in range(1 << q) if x.bit_count() == m]
            d = len(labels)
            arrows = []
            for i, j in product(range(q), repeat=2):
                if i == j:
                    continue
                L = np.zeros((d, d))
                for k, word in enumerate(labels):
                    if word & (1 << j) and not word & (1 << i):
                        L[labels.index(word ^ (1 << i) ^ (1 << j)), k] = 1
                arrows.append(L)
            close(sum(L.T@L for L in arrows), a*np.eye(d))
            Phi = sum(np.kron(L.T, L.T) for L in arrows)/a
            close(Phi, Phi.T)
            vals = np.linalg.eigvalsh(Phi)
            close(vals[-2:], [1-2/m, 1])
            # The exchange channel itself attains the coefficient exactly.
            flat = np.stack([M.ravel() for M in arrows])
            close(flat@flat.T, np.eye(q*(q-1))*a*d/(q*(q-1)))
            close(Phi@flat.T, (1-2/m)*flat.T)
            close(np.sum([np.trace(M)**2 for M in arrows]), 0.)
            recovery = sum(np.trace(A@B)**2 for A in arrows for B in arrows)/(a*d)**2
            close(recovery, 1/(q*(q-1)))
            # A general trace preserving channel, with no word invariance imposed.
            V = np.linalg.qr(rng.normal(size=(2*d,d))+1j*rng.normal(size=(2*d,d)))[0]
            for ops in ([np.eye(d)], [V[:d], V[d:]], [np.eye(d)[::-1]]):
                F = sum(abs(np.trace(B)/d)**2 for B in ops)
                loss = 1-sum(np.vdot(L, K.conj().T@L@K).real
                             for K in ops for L in arrows)/(d*a)
                close(loss, sum(np.vdot(K, K-sum(L.T@K@L for L in arrows)/a).real
                                for K in ops)/d)
                lo, hi = r.arrow_bounds(2*m, max(loss, 0))
                self.assertLessEqual(lo, F+1e-9)
                self.assertLessEqual(F, hi+1e-9)
            for g in (0, .5, 1-1/(2*m), 1):
                matrix = np.array([[g**((x^y).bit_count()) for x in labels] for y in labels])
                deficit = 1-sum(np.vdot(L, L*matrix) for L in arrows)/(d*a)
                close(deficit, 1-g*g)
                lo, hi = r.arrow_bounds(2*m, max(deficit, 0))
                self.assertLessEqual(lo, matrix.mean()+1e-9)
                self.assertLessEqual(matrix.mean(), hi+1e-9)
                self.assertLessEqual(matrix.mean(), 1-(1-g**q)*2*a/q**2+1e-9)

    def test_partition(self):
        for t in (1, 2):
            n = 3**t
            cylinders = {}
            counts = np.zeros(n)
            balance = second = 0
            for word in product('01', repeat=n):
                label, cube = r.assigned(''.join(word))
                self.assertTrue(all(a == '*' or a == b for a, b in zip(cube, word)))
                self.assertGreaterEqual(n-cube.count('*'), 2**t)
                self.assertEqual(cylinders.setdefault(cube, label), label)
                counts += [a != '*' for a in cube]
                balance += int(label)
                second += (cube.count('1')-cube.count('0'))**2
            self.assertEqual(sum(2**x.count('*') for x in cylinders), 2**n)
            close(counts/2**n, (.75)**t)
            close(second/2**n, (9/4)**t)
            self.assertEqual(balance, 2**(n-1))

    def test_walk(self):
        for L in range(2, 14, 2):
            for j in range(1, L+1):
                misses = 0
                for seq in product((-1, 1), repeat=L):
                    v = j
                    for s in seq:
                        v += s
                        if v == 0:
                            break
                    else:
                        misses += 1
                self.assertLessEqual(misses/2**L, 2*j/sqrt(L))
        for t in (4, 10, 16, 24, 32, 64):
            z = r.cylinders(t)
            self.assertEqual(z['n'] % 2, 0)
            self.assertLessEqual(2*(3**t+4**t), z['n'])
        self.assertGreater(r.cylinders(32)['lower'], .999)

    def test_small_cylinders(self):
        # Three control bits, one four-bit reserve and one unused bit.
        n = 8
        Z = words(n)
        bits = np.array([[int(c) for c in format(x, '08b')] for x in Z])
        D = len(Z)
        H = np.zeros((D, D))
        fixed = np.zeros((D, n))
        fail = 0
        for j, x in enumerate(Z):
            word = format(x, '08b')
            _, mask = r.assigned(word[:3])
            mask += '*'*5
            t = mask.count('1')-mask.count('0')
            for k in range(3, 7):
                if not t:
                    break
                t += 2*int(word[k])-1
                mask = mask[:k]+word[k]+mask[k+1:]
            if t:
                fail += 1
                continue
            fixed[j, :] = [a != '*' for a in mask]
            partner = ''.join(str(1-int(c)) if m == '*' else c for c, m in zip(word, mask))
            H[j, Z.index(int(partner, 2))] = 1
        close(H, H.T)
        close(np.diag(H[:, ::-1]), 0)
        self.assertLessEqual(np.linalg.norm(H, 2), 1+1e-9)
        for i in range(n):
            defect = fixed[:, i].mean()
            bad = defect+fail/D
            F = sum(best((np.eye(D)+s*H)/D, bits, i) for s in (-1, 1))/2
            self.assertGreaterEqual(F+1e-9, (1-bad+bad/sqrt(2))**2)
            # Signed marginal, divided by balance probability, agrees at both priors.
            for t in (.5, 1/3):
                r0 = (t*(1-t))**(n//2)
                q = r0*D
                m = np.zeros((2**n, 2**n))
                m[np.ix_(Z, Z)] = H*r0
                u = [x for x in range(2**n) if not x&(1 << (n-1-i))]
                v = [x+(1 << (n-1-i)) for x in u]
                self.assertLessEqual(np.linalg.norm(m[np.ix_(u,u)]+m[np.ix_(v,v)], 'nuc')/q,
                                     defect+1e-9)

    def test_cut_bound(self):
        for n in (4, 6, 8):
            for u in product((0, 1, 2), repeat=n):
                v = sorted(u)
                best_imbalance = sum(v[n//2:])-sum(v[:n//2])
                self.assertGreaterEqual(best_imbalance, n-u.count(1)-abs(sum(u)-n))
        for b in range(1, 13):
            votes = sum(abs(sum(t)) for t in product((-1, 1), repeat=b))
            self.assertEqual(r.vote(b), Q(votes, 2**b))
            # All compositions of b model arbitrary repeated sources.
            for mask in range(1 << (b-1)):
                bins = [1]
                for k in range(b-1):
                    if mask & (1 << k):
                        bins.append(1)
                    else:
                        bins[-1] += 1
                mean = Q(sum(abs(sum(a*t for a, t in zip(bins, seq)))
                             for seq in product((1, -1), repeat=len(bins))), 2**len(bins))
                self.assertGreaterEqual(mean, r.vote(b))
        self.assertEqual(r.visits(1, 1), Q(5, 2))
        for c in range(1, 13):
            self.assertGreaterEqual(r.visits(c, 3*c*c), 2+Q(1, 3*c+1))

    def test_paths(self):
        rng = np.random.default_rng(201)
        total = 0
        for w in (1, 2, 4, 8):
            for k in range(w+1):
                for a, b in product(combinations(range(w), k), repeat=2):
                    paths = r.switch_paths(w, a, b)
                    self.assertEqual({p[0] for p in paths}, set(a))
                    self.assertEqual({p[-1]-w for p in paths}, set(b))
                    self.assertEqual(len({x for p in paths for x in p}), sum(map(len, paths)))
                    raw = list(rng.integers(0, 2, size=4*w-2))
                    target = raw.copy()
                    for p in paths:
                        u, v = p[0], p[-1]
                        target[u], target[v] = raw[v], raw[u]
                    out, count = r.run_switches(w, raw, paths)
                    self.assertEqual(out, target)
                    self.assertEqual(count, 6*len(r.route_graph(w)))
                    total += 1
        self.assertEqual(total, sum(comb(2*w, w) for w in (1, 2, 4, 8)))

    def test_fixed_schedule(self):
        # Four groups with all ordered cross-group runs, including empty ones.
        n, w = 8, 2
        groups = [list(range(j, j+w)) for j in range(0, n, w)]
        schedules = set()
        for x in words(n):
            data = [x >> i & 1 for i in range(n)]
            target = [1-k for k in data]
            # Augmenting paths choose the external settings.
            match = {}
            def augment(i, seen):
                for j in range(n):
                    if data[j] or i//w == j//w or j in seen:
                        continue
                    seen.add(j)
                    if j not in match or augment(match[j], seen):
                        match[j] = i
                        return True
                return False
            for u in range(n):
                if data[u]:
                    self.assertTrue(augment(u, set()))
            route = []
            for a, b in product(groups, repeat=2):
                if a == b:
                    continue
                chosen = [(i, j) for j, i in match.items() if i in a and j in b]
                src = [a.index(i) for i, j in chosen]
                dst = [b.index(j) for i, j in chosen]
                paths = r.switch_paths(w, src, dst)
                ids = (a+b+[i for i in range(n) if i not in a+b])[:4*w-2]
                result, count = r.run_switches(w, [data[i] for i in ids], paths)
                for k, v in zip(ids, result):
                    data[k] = v
                route.append((tuple(ids), count))
            schedules.add(tuple(route))
            self.assertEqual(data, target)
        self.assertEqual(len(schedules), 1)

    def test_settings_count(self):
        from itertools import permutations
        for n in (4, 6):
            best_count = 0
            for perm in permutations(range(n)):
                k = sum(all(((x >> j) ^ (x >> p)) & 1 for j, p in enumerate(perm))
                        for x in words(n))
                best_count = max(k, best_count)
            self.assertEqual(best_count, 2**(n//2))

    def test_update(self):
        for n in (6, 8):
            h = 2**n
            A = np.diag([float(2**(n-x.bit_count()))/3**n for x in range(h)])
            S = np.diag([int(x in words(n)) for x in range(h)])
            for s in (-1, 1):
                M = (np.eye(h)+s*S[::-1])/2
                ops = list(kraus(n, s))
                close(sum(K.T@K for K in ops), M)
                close(sum(K@K.T for K in ops), M)
                close(sum(K@A@K.T for K in ops), A@M)
                W = code(n, s)
                d = W.shape[1]
                close(sum(abs(np.trace(W.T@K@W)/d)**2 for K in ops), 1/d)
                close(sum(K@W@W.T@K.T for K in ops), W@W.T)
                # The output, freshly purified, corrects a single loss.
                for U in (W[:h//2], W[h//2:]):
                    close(U.T@U, np.eye(d)/2)
                close(W[:h//2].T@W[h//2:], 0)

    def test_patterns(self):
        for n in (6, 8):
            mask = 2**n-1
            for s in (-1, 1):
                out = coefficients(n, s)
                predicted = {}
                for x in range(mask+1):
                    for a, b, c in product((0, 1), repeat=3):
                        key = (x, x^(mask*a), x^(mask*b), x^(mask*c))
                        if x.bit_count()*2 == n:
                            predicted[key] = .25*s**(a+b+c)
                        elif (a,b,c) == (0,0,0):
                            predicted[key] = .5
                        elif (a,b,c) == (1,0,1):
                            predicted[key] = .25
                self.assertEqual(out, predicted)
                self.assertEqual(cut_rank(n, out), r.pair_rank(n))

    def test_transfer_regions(self):
        for m in range(3, 21):
            for a in range(1, m//2+1):
                self.assertEqual(r.transfers(m, a), balanced_transfers(m, a))
        counts = list(r.blocks())[1:]
        self.assertEqual(min(row[1] for row in counts), 145)
        self.assertEqual(min(row[2] for row in counts), 121)

    def test_sampled_cut(self):
        # Arbitrary Kraus directions on the labels. Average the number of
        # distinct coherent transfer blocks over cuts and representative choices.
        rng = np.random.default_rng(1818)
        n = 6
        m = n//2
        Z = np.array([[x >> i & 1 for i in range(n)] for x in words(n)])
        for size in (1, 2, 3, 7):
            lab = rng.integers(size, size=len(Z)//2)
            lab = np.r_[lab, lab[::-1]]
            gram = (lab[:, None] == lab).astype(float)
            scores = []
            for L in combinations(range(n), m):
                j = Z[:, L].sum(axis=1)
                choices = [np.flatnonzero(j == k) for k in range(m+1)]
                scores.append(sum(np.mean(gram[np.ix_(x, y)]) if x is not y else 1.
                                  for x, y in product(choices, repeat=2)))
            self.assertGreaterEqual(np.mean(scores)+1e-10, (m+1)**2*gram.mean())

    def test_tables(self):
        for func, name in ((r.table, 'bounds.csv'), (r.blocks, 'transfers.csv')):
            with Path(__file__).with_name(name).open() as f:
                self.assertEqual(list(csv.reader(f)), [list(map(str, row)) for row in func()])


if __name__ == '__main__':
    unittest.main(verbosity=2)
