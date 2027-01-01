"""Finite chiral oscillator test of a collective shear on arithmetic cells.

Three oscillators per primitive pair. All cells participate in a joint
interaction. Compare two cuts by tracing out the middle mode on some cells.
The calculation uses the full correlated covariance on each retained system.
"""
import csv
from math import gcd
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_legendre
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/"second-law"))
from current import J, reference, compare  # noqa: E402


def three_modes(n):
    # Centers -2.5, 0, 2.5. The neighboring blocks are already calibrated.
    pair = reference(n)
    u, w = roots_legendre(n)
    tests = np.stack([(1-u*u)**4, 8*u*(1-u*u)**3])*w

    def block(d):
        return -(tests @ ((d+u[None,:]-u[:,None])**-2)) @ tests.T

    scale = pair[:2, 2:]/block(2.5)
    assert np.linalg.matrix_rank(scale, tol=1e-11)==1
    v = np.zeros((6, 6))
    v[:4, :4] = v[2:, 2:] = pair
    v[:2, 4:] = scale*block(5.)
    v[4:, :2] = v[:2, 4:].T
    assert min(np.linalg.eigvalsh(v + 1j*np.kron(np.eye(3), J))) > 0
    return v


def run(v, modulus, profile, eps):
    labels = [(i,j) for i in range(modulus) for j in range(modulus)
              if gcd(i,j,modulus)==1]
    n = len(labels)
    region = np.array([i%2==0 for i,_ in labels])
    assert 3*sum(region)==n
    coeff = np.where(region, profile, 1.)
    coeff /= np.linalg.norm(coeff)
    initial = np.kron(np.eye(n), v)
    omega = np.kron(np.eye(3*n), J)
    # U = exp(i eps X_left(e) X_right(e)) with collective positions.
    shear = np.eye(6*n)
    shear[1::6,4::6] = shear[5::6,0::6] = 2*eps*np.outer(coeff, coeff)
    np.testing.assert_allclose(shear@omega@shear.T, omega, atol=1e-14)
    final = shear@initial@shear.T
    middle = np.arange(6*n)//2%3==1
    np.testing.assert_array_equal(final[middle][:,middle], initial[middle][:,middle])

    def cut(shift):
        idx = np.flatnonzero(np.tile([False, False, True, True, True, True], n)
                             & ~(np.repeat(shift, 6) & middle))
        mask = np.ix_(idx,idx)
        return np.array(compare(initial[mask], omega[mask], final[mask]))

    early = cut(np.zeros(n, dtype=bool))
    late = cut(np.ones(n, dtype=bool))
    partial = cut(region)
    whole = early[1]-late[1]
    part = early[1]-partial[1]
    expected = coeff[region]@coeff[region]
    assert abs(whole)>1e-10
    assert min(early[2]-partial[2], partial[2]-late[2]) >= -1e-12
    np.testing.assert_allclose(part, whole*expected, rtol=0., atol=5e-14)
    return [modulus,n,profile,eps,whole,part,expected,part/whole,
            partial[0]-early[0],early[2]-partial[2]]


if __name__=="__main__":
    v=three_modes(192)
    np.testing.assert_allclose(v,three_modes(128), rtol=1e-11, atol=1e-13)
    rows=[run(v,m,p,e) for m in (2,4,6,8,12) for p in (1,2) for e in (-.001,.001)]
    assert rows[0][4]*rows[1][4] < 0.
    for row in rows:
        np.testing.assert_allclose(row[4],rows[int(row[3]>0)][4],atol=5e-14,rtol=0.)
    print("Primitive cell counts", [int(row[1]) for row in rows[::4]])
    print("Total modular compensation at opposite shears %.10g, %.10g" %
          (rows[0][4], rows[1][4]))
    print("Maximum error in the measured transverse fraction %.6g" %
          max(abs(row[6]-row[7]) for row in rows))
    with (ROOT/"cells.csv").open("w", newline="") as stream:
        out=csv.writer(stream, lineterminator="\n")
        out.writerow("modulus cells amplitude_ratio epsilon total part target_fraction "
                     "observed_fraction matter_increment corrected_increment".split())
        out.writerows([f"{value:.13g}" for value in row] for row in rows)
