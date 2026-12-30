"""Information, phase convention and the sharp distance to G2 derivations."""
from math import log2
import numpy as np
import sympy as sp
from readout import x, q, eigenvalues
from centers import data
from rigidity import write


def analytic():
    for t in (1, -1):
        u, v = eigenvalues(x, q, t)
        z = [(sp.expand((a-b)/2), sp.expand((a+b)/2)) for a,b in zip(u, v)]
        # log((a+b)/(a-b)) = 2 b/a + O(x^3) when b=O(x).
        w = [sp.expand(2*b*(2-a)).series(x, 0, 3).removeO().expand() for b,a in z]
        c = q+t*(1-q)/3
        for m, item in enumerate(w, 1):
            assert sp.expand(item.coeff(x, 1)-2*m*c) == 0
        if t == -1:
            assert [s.subs(q, sp.Rational(1,4)) for s in w] == [x*x, x*x/2, -3*x*x]
        else:
            assert sp.expand(w[0]+w[1]-w[2]-2*(q+2)*(4*q-1)*x*x) == 0
    print('Both signed weak-coherence expansions verified.')


def distances(w):
    # For positive frequencies sorted by magnitude, test the closest signed sum.
    a, b, c = sorted(abs(z) for z in w)
    return abs(a+b-c)/3


def at(a, b, t):
    u, v = eigenvalues(a, b, t)
    w = [sp.log(s/r).evalf(50) for s, r in zip(u, v)]
    D = sum(m*(s-r)*z/20 for m, s, r, z in zip([5,4,1], u, v, w))
    return w, D


def labels():
    words, D, z = data(3)
    A = ((z[0] != z[1:]).T).astype(float)
    for b in [0., .1, .25, .5, .75, 1.]:
        p = np.column_stack([np.full(20, b), A*(1-b)/3])
        mu = p.mean(axis=0)
        ent = lambda s: -sum(k*log2(k) for k in s if k > 0)
        assert abs(ent(mu)-np.mean([ent(s) for s in p])-(1-b)*log2(5/3)) < 1.e-13
        m = np.sqrt(p)
        for t in (1, -1):
            v = m.copy()
            if t == -1:
                v[:,1:] *= z[0][:,None]
            assert np.allclose(v*v, p)
            if t == 1:
                assert np.allclose(np.linalg.eigvalsh(v.T@v/20),
                                   [0]+[(1-b)/10]*4+[(3+2*b)/5])
            else:
                eigen = [b, 3*(1-b)/5]+[(1-b)/10]*4
                assert np.allclose(np.linalg.eigvalsh(v.T@v/20), sorted(eigen))
    print('Classical position information and both coherent pointer spectra checked.')


def main():
    analytic()
    labels()
    rows = []
    for y in map(sp.Rational, ['1e-7','.001','.01','.05','.1','.2','.5','.8','.95']):
        _, initial = at(y, sp.Integer(1), 1)
        hit = (y*sp.log((1+y)/(1-y))).evalf(50)
        assert initial > hit
        for b in [sp.Integer(0),sp.Rational(1,49),sp.Rational(1,4),sp.Rational(1,2),sp.Integer(1)]:
            flag = b*initial+(1-b)*hit
            bits = (1-b)*log2(5/3)
            for t in (1, -1):
                w, D = at(y, b, t)
                assert D <= flag+sp.Float(1.e-40)
                delta = w[0]+w[1]-w[2]
                err = distances(w)
                if y < 1.e-6 and b == sp.Rational(1,4):
                    target = sp.Rational(71,12)*y**3 if t == 1 else y**2/2
                    assert abs(err/target-1) < .0001
                rows.append([float(y), str(b), t, *[f'{float(v):.12g}' for v in
                          (bits, initial, hit, flag, D, *w, delta, err)]])
    write('information', 'x q phase word_bits input_nats hit_nats flag_nats reduced_nats w1 w2 w3 signed_defect distance', rows)
    print(len(rows), 'clock and entropy comparisons verified with high precision.')


if __name__ == '__main__':
    main()
