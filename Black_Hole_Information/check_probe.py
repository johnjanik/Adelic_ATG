"""Independent finite checks for BHI-01. Run with Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import atan, cos, exp, isclose, log, pi, sin, sqrt
from pathlib import Path
import csv
import unittest
import probe


class Checks(unittest.TestCase):
    def test_partial_trace(self):
        # Build the unnormalized real wavefunction in the bit basis.
        for L, r in product(range(2, 8), (-2, 0, 1, 3)):
            weights = [F(2)**r] + [F(1)] * (L-1)
            z = sum(w*w for w in weights)
            for j in range(L+1):
                # Split each index into left and right strings. Sum over the right.
                states = [(1 << k, w) for k, w in enumerate(weights)]
                red = {}
                for (x, w), (y, v) in product(states, repeat=2):
                    if x >> j == y >> j:
                        key = (x % (1 << j), y % (1 << j))
                        red[key] = red.get(key, 0) + w*v/z
                purity = sum(value**2 for value in red.values())
                q = probe.excitation_probability(L, j, r)
                self.assertEqual(1-red.get((0, 0), 0), q)
                self.assertEqual(probe.replica_moment(q, 2), purity)
                self.assertEqual(probe.replica_moment(q, 1), 1)

    def test_replicas_and_means(self):
        self.assertAlmostEqual(probe.page(2, 1), 1/3)
        self.assertEqual(probe.sector_haar(2, 1), F(1, 2))
        self.assertAlmostEqual(probe.binary_entropy(F(1, 2)), log(2))
        for j in range(9):
            q = probe.excitation_probability(8, j, 1)
            eps = 1e-6
            moment = lambda n: ((float(q)**n) + (float(1-q)**n))
            self.assertAlmostEqual(probe.binary_entropy(q),
                                   (moment(1-eps)-moment(1+eps))/(2*eps), 8)
            self.assertAlmostEqual(probe.page(8, j), probe.page(8, 8-j))
            self.assertLessEqual(float(probe.sector_haar(8, j)),
                                 probe.binary_entropy(F(j, 8)) + 1e-15)
        self.assertAlmostEqual(probe.page(8, 4), 2.2748659696)
        self.assertEqual(probe.sector_haar(8, 4), F(533, 840))

    def test_mirror(self):
        for r in range(-4, 5):
            b, error = probe.mirror_pair(r)
            a = 2**r
            # Compute the vector residual on both inputs in the physical basis.
            for w in (1, a):
                self.assertAlmostEqual(abs(w-b)/sqrt(1+w*w), error)
            self.assertAlmostEqual(error * (sqrt(2) + sqrt(1+a*a)), abs(1-a))
        self.assertAlmostEqual(probe.mirror_pair(1)[1], 1/(sqrt(2)+sqrt(5)))

    def test_dyadic_restriction(self):
        for n in range(1, 9):
            for r in range(-3, 4):
                for indices in product((0, 1), repeat=n):
                    w = F(2)**(r*sum(indices))
                    self.assertEqual(w*F(2)**(-r*sum(indices)), 1)
                    self.assertLessEqual(max(w.numerator, w.denominator), 2**(n*abs(r)))

    def test_opposite_mirrors(self):
        self.assertAlmostEqual(probe.mirror_pair(0, -1)[0], 0.0)
        self.assertAlmostEqual(probe.mirror_pair(0, -1)[1], 1/sqrt(2))

    def test_shell_overlap(self):
        for m in range(1, 32):
            uniform, optimum = probe.shell_contrast(m)
            a = [sqrt(2/(m+1))*sin(j*pi/(m+1)) for j in range(1, m+1)]
            self.assertAlmostEqual(sum(x*x for x in a), 1)
            self.assertAlmostEqual(sum(x*y for x, y in zip(a, a[1:])), optimum)
            self.assertGreaterEqual(optimum+1e-14, uniform)

    def test_fixed_packet_return(self):
        for shells in (1, 3, 17):
            for steps in (1, 3, 6, 100):
                support = set(range(shells))
                count = sum(len(support & {j-k for j in support}) for k in range(steps))
                self.assertEqual(probe.mean_return(shells, steps), F(count, shells*steps))
        self.assertEqual(probe.mean_return(3, 100), F(1, 50))
        self.assertEqual(probe.mean_return(100, 3), F(99, 100))

    def test_packet_loss(self):
        self.assertAlmostEqual(probe.packet_loss(10), 0.3149173080183104)
        self.assertAlmostEqual(probe.packet_loss(10, 0), 2*atan(10)/pi)
        self.assertAlmostEqual(probe.packet_loss(1e12), exp(-1))
        # Independent midpoint quadrature for the real overlap at T=10.
        for d in (0, 0.1, 0.5):
            dt = 20/40000
            integral = sum(cos(d*t)/(1+t*t) for t in
                           ((k+0.5)*dt-10 for k in range(40000))) * dt / pi
            self.assertGreaterEqual(integral**2/(2*atan(10)/pi)+1e-8,
                                    probe.packet_loss(10, d))

    def test_form_mean(self):
        self.assertEqual(probe.form_mean((2, 3), 1), F(1, 6))
        for beta in (1, 2):
            t = 2**(-beta)
            samples = [(1-t)**2/(1+t*t-2*t*cos(2*pi*k/256)) for k in range(256)]
            self.assertTrue(isclose(sum(samples)/256, float(probe.form_mean((2,), beta))))
        with self.assertRaises(ValueError):
            probe.form_mean((2, 4), 1)

    def test_character_and_return(self):
        # At p=2 the compensating unit at 3 is 2^{-1} modulo 3.
        sign = {1: 1, 2: -1}[pow(2, -1, 3)]
        self.assertEqual(sign, -1)
        for k in range(-3, 4):
            self.assertAlmostEqual(cos((2*k+1)*pi), sign)
            self.assertAlmostEqual(cos(2*k*pi), 1)

    def test_table(self):
        with Path(__file__).with_name("cuts.csv").open(newline="") as f:
            self.assertEqual(list(csv.reader(f)), [list(map(str, row)) for row in probe.table(8, 1)])


if __name__ == "__main__":
    unittest.main(verbosity=2)
