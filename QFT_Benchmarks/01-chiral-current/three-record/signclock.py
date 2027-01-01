"""Exact formulas and finite-matrix checks for the marked doubling clock."""
from pathlib import Path
import sys
from math import log, sin, cos, atanh, pi
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'flux'))
from crossings import save
from stream import a, r, row, mid, F, Z, measure, over

weights = np.array([a, r*a, 1-(1+r)*a])
f = np.array([1., -1/r, 0.])
p2 = mid(over(measure(True, [F(2)]), Z))


def responses(d, t):
    phase = [2*t*atanh(d/r**j) for j in range(3)]
    x, y, z = phase
    only_flag = a*a*(sin(x)-2*r*sin(y)+r*r*sin(z))
    one_pair = a*d*(cos(y)-cos(x))
    joint = a*(sin(x)+sin(y))
    return np.array([only_flag, one_pair, joint])


def direct(d, t):
    # Exact flag-source ratio 1/2, with two incoming signs and flipped targets.
    flags = np.array([1., -1., 1., -1.])
    mass = np.array([2., 2., 1., 1.])/6
    base = np.einsum('i,j,k->ijk', mass, weights, weights)
    h = base*(1+d*np.einsum('i,j,k->ijk', flags, f, f))
    for i in range(3):
        assert np.linalg.norm(h.sum(axis=i)-base.sum(axis=i)) < 3e-16
    phases = np.diag(np.exp(1j*t*np.log(h.ravel())))
    E = np.diag([1., 0., 0.])
    preds = []
    for j in range(2):
        raw = np.zeros((4, 4))
        raw[3-j, j] = 1.
        tests = []
        for p, b in [(np.eye(3), np.eye(3)), (E, np.eye(3)), (E, np.diag(f))]:
            A = np.kron(raw, np.kron(p, np.eye(3)))
            B = np.kron(np.eye(12), b)
            state = np.diag(h.ravel())
            norm = np.trace(state@A.T@A)
            val = np.trace(state@A.T@phases@A@phases.conj().T@B)
            tests.append(2**(1j*t)*val/norm)
        preds.append(np.array(tests))
    v = (preds[1]-preds[0])/2
    return np.array([v[0].imag, v[1].real, v[2].imag])


if __name__ == '__main__':
    count = 0
    for d in [-.9, -.5, -.1, 0, .01, .25, .5, .8]:
        for t in [-1., 0, .0625, .4, 1., 2., 3.5]:
            assert max(abs(responses(d, t)-direct(d, t))) < 6e-15
            count += 1
    print(count, 'joint-clock matrix comparisons for each of three tests')
    print('source masses, oriented flag, selected pair', p2/2, a*p2/2)
    print('delta, one-flag response at 1/16, one-pair and overlap at 1, pulse excess at 1000')
    table = []
    for i in range(-50, 51):
        d = i/100
        x = responses(d, 1/16)[0]
        y, z = responses(d, 1)[1:]
        results = [d, x, y, z, row(1000, d)[1]]
        if i:
            assert all(v*d > 0 for v in results[1:])
        if i in (1, 10, 25, 50):
            print(*[f'{v:.12g}' for v in results])
        table.append(results)
    save('clocks', 'delta flag pair joint excess', table)
    assert (1-r**-2)**2 > 2*(1/16)**2*(4/3)**3*(1+r**-2)**2
    assert 2*atanh(.5)<pi
