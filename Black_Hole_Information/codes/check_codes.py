"""Direct matrix tests for BHI-02. NumPy is used only by these checks.

Bits are numbered from zero here, with the first bit least significant.
"""
import csv
from fractions import Fraction
from itertools import combinations, product
from math import cos, sin, sqrt, log
from pathlib import Path
import unittest
import numpy as np

import codes


def shell(n, k):
    return [x for x in range(2**n) if x.bit_count() == k]


def encoder(n, a=1):
    xs = [x for x in shell(n, n//2) if not x & 1]
    w = np.zeros((2**n, len(xs)))
    for j, x in enumerate(xs):
        w[x, j] = 1
        w[(2**n-1)^x, j] = a
    return w / np.hypot(1, a)


def branches(w, i):
    ids = np.arange(len(w))
    return [w[((ids >> i) & 1) == bit] for bit in (0, 1)]


def swap(n, i, j):
    x = np.arange(2**n)
    diff = ((x >> i) ^ (x >> j)) & 1
    return x ^ (diff << i) ^ (diff << j)


def four_terms(n, i, j, sign):
    # Remove site i and evaluate the formula on the full survivor space.
    active = (2**(n-1)-1) ^ (1 << (j-(j > i)))
    ids = np.arange(2**(n-1))
    k = np.eye(len(ids))[ids ^ active]
    h = np.diag([(-1)**(n//2 + (int(x) & active).bit_count()) for x in ids])
    return (np.eye(len(ids)) + h + sign*k - sign*k@h)/2


def commutant_dimension(ops):
    d = len(ops[0])
    eye = np.eye(d)
    rows = [np.kron(op, eye)-np.kron(eye, op.T) for op in ops]
    return d*d - np.linalg.matrix_rank(np.vstack(rows), tol=1e-8)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-10, rtol=1e-10)


class Checks(unittest.TestCase):
    def test_modular_average(self):
        # Integrate every frequency by a discrete Fourier sum without aliasing.
        for n in range(2, 9):
            weights = np.array([x.bit_count() for x in range(2**n)])
            phases = np.exp(-2j*np.pi*np.outer(np.arange(n+1), n-2*weights)/(n+1))
            g = np.diag(phases.mean(axis=0))[::-1]
            if n % 2:
                close(g, 0)
            else:
                for sign in (-1, 1):
                    w = encoder(n, sign)
                    close((g@g+sign*g)/2, w@w.T)
                    self.assertEqual(w.shape[1], codes.dimension(n))

    def test_representatives_and_transfer(self):
        for n, s in product((4, 6, 8), (1, -1)):
            w = encoder(n, s)
            u = w.T@w[swap(n, 1, 2)]
            v = w.T@w[swap(n, 2, 3)]
            close(np.linalg.norm(u@v-v@u, 2), sqrt(3))
            for i in range(n):
                b = branches(w, i)
                a = np.roll(np.eye(w.shape[1]), 1, axis=0)
                rep = sum(2*f@a@f.T for f in b)
                for j in range(2):
                    close(rep@b[j], b[j]@a)
                for j, k in product(range(2), repeat=2):
                    close(b[j].T@b[k], np.eye(w.shape[1])*((j == k)/2))
                    # e_jk transfers to the opposite matrix unit.
                    mirror = 2*b[k]@b[j].T
                    for l in range(2):
                        close(mirror@b[l], b[k]*(l == j))

    def test_four_product_terms(self):
        for n, s in product((4, 6, 8), (1, -1)):
            w = encoder(n, s)
            for i, j in combinations(range(n), 2):
                b = four_terms(n, i, j, s)
                close(b@b, np.eye(len(b)))
                for src, target in zip(branches(w, i), branches(w[swap(n, i, j)], i)):
                    close(b@src, target)

    def test_all_invariant_projections(self):
        # The distance-one Johnson adjacency has m+1 distinct eigenvalues.
        for n in (4, 6, 8):
            xs = shell(n, n//2)
            adj = np.array([[(x^y).bit_count() == 2 for y in xs] for x in xs], float)
            l, v = np.linalg.eigh(adj)
            vals = np.unique(l.round(8))
            self.assertEqual(len(vals), n//2+1)
            eig = [v[:, np.isclose(l, a)] for a in vals]
            z = np.diag([1-2*(x & 1) for x in xs])
            optimizers = 0
            for mask in range(1, 1 << len(vals)):
                q = np.hstack([e for j, e in enumerate(eig) if (mask >> j) & 1])
                a = q.T@z@q
                close(a@a@a, a)
                if np.linalg.norm(a) < 1e-8:
                    self.assertLessEqual(q.shape[1], len(xs)//2)
                    if q.shape[1] == len(xs)//2:
                        optimizers += 1
                        self.assertTrue(any(np.allclose(q@q.T, w@w.T)
                                            for w in (encoder(n,s)[xs] for s in (1,-1))))
                else:
                    close(np.linalg.eigvalsh(a)[[0,-1]], [-1,1])
            self.assertEqual(optimizers, 2)

    def test_filtered_pair(self):
        for n, a in product((4, 6, 8), (0.5, 1, 2, 4)):
            w = encoder(n, a)
            for j in (1, 3):
                action = w.T@w[swap(n, 2, j)]
                b = branches(w, 2)
                d = [np.diag(np.linalg.norm(f, axis=0)) for f in b]
                isos = [f / np.diag(h) for f, h in zip(b,d)]
                mapped = sum(h@action@h for h in d)
                rep = sum(t@mapped@t.T for t in isos)
                residual = np.vstack([rep@f-f@action for f in b])
                close(np.linalg.norm(residual, 2), float(codes.filter_error(Fraction(a))))
                close(rep, rep.T)

    def test_cyclic_code(self):
        for n in (3, 6, 9):
            todo = set(shell(n, n//3))
            vs = []
            while todo:
                x = next(iter(todo))
                orbit = {(x >> j) | ((x & (2**j-1)) << (n-j)) for j in range(n)}
                todo -= orbit
                v = np.zeros(2**n)
                v[list(orbit)] = 1/sqrt(len(orbit))
                vs.append(v)
            w = np.array(vs).T
            self.assertEqual(len(vs), codes.cyclic_dimension(n))
            for i in range(n):
                x,y = branches(w,i)
                close(y.T@y, np.eye(len(vs))/3)
                close(x.T@y, 0)

    def test_regions(self):
        for n in range(4, 26, 2):
            for t in range(1,n):
                self.assertEqual(sum(l*r for l,r in codes.survivor_blocks(n,t)), codes.dimension(n))
        for n, s in product((4,6), (-1,1)):
            w = encoder(n,s)
            for t in range(1,4):
                # Compress every matrix unit on the first t records.
                b = w.reshape(-1, 2**t, w.shape[1]).transpose(1,0,2)
                ops = [x.T@y for x in b for y in b]
                expected = sum(r*r for _,r in codes.survivor_blocks(n,t))
                self.assertEqual(commutant_dimension(ops), expected)
            common = []
            for i,j in combinations(range(n),2):
                z = np.array([(-1)**(((x>>i)^(x>>j))&1) for x in range(len(w))])
                common.extend([w.T@(z[:,None]*w), w.T@w[swap(n,i,j)]])
            self.assertEqual(commutant_dimension(common),1)

    def test_collective(self):
        # L=2, test the full ambient matrices and both balanced subspaces.
        i = np.eye(8)
        t = 1/sqrt(2)
        a, b = [cos(t)*i+1j*sin(t)*i[swap(3,j,j+1)] for j in (0,1)]
        u, v = np.kron(a,a), np.kron(b,b)
        err, comm, power, floor = codes.collective(2)
        for sign in (1,-1):
            w = encoder(6, sign)
            close(np.linalg.norm(w.T@(u@v-v@u)@w,2), comm)
            close((w@w.T)@u@w, u@w)
            self.assertLessEqual(np.linalg.norm((u-np.eye(64))@w,2), err+1e-10)
            # Pick a pair with different first two bits and project onto reversed parity.
            first = next(c for c in w.T if all((x&3) in (1,2) for x in np.flatnonzero(c)))
            z = np.array([(-1)**((x^(x>>2))&1) for x in range(64)])
            sign0 = z[np.flatnonzero(first)[0]]
            moved = np.linalg.matrix_power(u,power)@first
            close(np.linalg.norm(moved[z != sign0]), floor)
        for l in (4, 40, 400, 4000):
            t = 1/sqrt(l)
            a,b = [cos(t)*i+1j*sin(t)*i[swap(3,j,j+1)] for j in (0,1)]
            eig = np.linalg.eigvals(a.conj().T@b.conj().T@a@b)
            close(max(abs(eig**l-1)), codes.collective(l)[1])

    def test_symmetric_sources(self):
        for n in (4, 6, 8):
            xs = shell(n, n//2)
            d = len(xs)
            f = np.eye(d)[::-1]
            bias, best, _ = codes.selection(n)
            # A modular rotation of the Hadamard-prepared product.
            a = np.array([[0.5, 1j/6], [-1j/6, 0.5]])
            state = np.array([[1]])
            for _ in range(n):
                state = np.kron(state,a)
            w = state[np.ix_(xs,xs)]
            w = w/np.trace(w)
            close(np.trace(f@w), bias)
            # The optimal exchangeable mixture reaches the lower bound.
            beta = 1/(d-1)
            omega = ((1-beta)*np.eye(d)+beta*np.ones((d,d)))/d
            target = (np.eye(d)+f)/d
            close(sum(abs(np.linalg.eigvalsh(omega-target)))/2, best)
            for sign in (-1,1):
                # Average products with just one global constraint.
                vs = []
                for es in product((1,-1), repeat=n-1):
                    v = np.ones(1)
                    for e in (*es, sign*np.prod(es)):
                        v = np.kron([sqrt(2/3), e/sqrt(3)], v)
                    vs.append(v)
                vs = np.array(vs)
                weights = np.array([x.bit_count() for x in range(2**n)])
                avg = vs.T@vs / len(vs)
                avg *= weights[:,None] == weights[None,:]
                prod = (1/3)**weights*(2/3)**(n-weights)
                delta = avg - np.diag(prod)
                model = np.zeros_like(delta)
                model[np.ix_(xs,xs)] = sign*(2/9)**(n//2)*f
                close(delta,model)
                close(avg[np.ix_(xs,xs)]/prod[xs].sum(), (np.eye(d)+sign*f)/d)
                for i in range(n):
                    ids = np.arange(len(avg))
                    zero = ids[((ids>>i)&1) == 0]
                    one = zero+(1<<i)
                    close(delta[np.ix_(zero,zero)]+delta[np.ix_(one,one)],0)

    def test_one_extra_replica(self):
        # Work on the two active weight spaces independently. Each row of a
        # deletion map extracts one possible survivor word.
        for m in (2,3,4):
            n = 2*m
            xs = shell(n,m)
            d = len(xs)
            f = np.eye(d)[::-1]
            adj = np.array([[(x^y).bit_count()==2 for y in xs] for x in xs],float)
            k = (m*np.eye(d)+adj)/(m*(m+1))
            close(np.linalg.eigvalsh(k)[[0,-1]], [0,1])
            for sign in (-1,1):
                close(np.trace((np.eye(d)+sign*f)@k)/d, 1/(m+1))
            for bit in (0,1):
                words = shell(n+1,m+bit)
                eye = np.eye(len(words))
                look = {x:j for j,x in enumerate(words)}
                slices = []
                for i in range(n+1):
                    rows = [look[(x%(1<<i))+(bit<<i)+((x>>i)<<(i+1))] for x in xs]
                    slices.append(eye[rows])
                b = sum(t.T@f@t for t in slices)
                close(sum(t.T@t for t in slices), (m+1)*eye)
                close(sum(t.T@k@t for t in slices)/(m+1), (b/(m+1))@(b/(m+1)))
                # Requiring every slice to be in one sign code leaves just
                # the constant line for plus and nothing for minus.
                for s in (1,-1):
                    constraint = np.vstack([t-s*f@t for t in slices])
                    self.assertEqual(len(words)-np.linalg.matrix_rank(constraint),
                                     int(s==1))
                _, _, lower = codes.selection(n)
                close((1-2*lower)**2, 1/(m+1)+lower)

    def test_data(self):
        for n in (6,12,60,120,600):
            bits,tr,ar,cy = codes.rates(n)
            close(ar-tr, log(9/8)/2)
            self.assertLessEqual(cy, log(n*(n+1))/n)
            self.assertLess(bits,1)
        with Path(__file__).with_name("rates.csv").open(newline="") as f:
            self.assertEqual(list(csv.reader(f)), [list(map(str,r)) for r in codes.table()])


if __name__ == "__main__":
    unittest.main(verbosity=2)
