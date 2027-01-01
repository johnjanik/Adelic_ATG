"""Autonomous overlap generator. Exact rational identities and sign checks."""
import csv
from fractions import Fraction as Q
from itertools import product

from pathlib import Path
import numpy as np
from scipy.linalg import expm, norm
import sympy as sp
from signclock import row, save
from stream import binary, cost

X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
Y = 1j*X@Z
I = np.eye(2)
k = np.kron
read = k(Z, I)


def generator(F, u, s):
    return k(X, I)+s*k(Z, I+X)+F*k(I, X)+s*u*k(I, Z)


def spin(p):
    return (I+p*Y)/2


def superop(F, u, s, p):
    H = generator(F, u, s)
    def L(v):
        x = v.reshape(4, 4)
        order = np.trace(x.reshape(2, 2, 2, 2), axis1=1, axis2=3)
        return (1j*(H@x-x@H)+k(order, spin(p))-x).ravel()
    return np.array([L(v) for v in np.eye(16)]).T


def value(F, u, s, p, t):
    L = superop(F, u, s, p)
    if t is None:
        L[0] = np.eye(4).ravel()
        state = np.linalg.solve(L, np.eye(16)[0]).reshape(4, 4)
    else:
        state = (expm(t*L)@k(I/2, spin(p)).ravel()).reshape(4, 4)
    assert abs(np.trace(state)-1) < 2e-13 and norm(state-state.conj().T) < 1e-13
    assert np.linalg.eigvalsh(state).min() > -1e-13
    return np.trace(read@state).real


def R(p):
    return 8*p*(74*p+257)/(936*p*p-200*p-10949)


def delta(p):
    return (R(p)-R(-p))/4


def dwell(g):
    a = g*g
    return -256*g*(7*a*a+80*a+112)/((a**3+24*a*a+80*a+64)*(a**3+56*a*a+784*a+3136))


def exact():
    # Row-major matrix units. The reset keeps the order marginal.
    x, z, i = sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1), sp.eye(2)
    y = sp.I*x*z
    K = sp.kronecker_product
    h = K(x, i)+K(z, i+x)+K(i, x+z)
    M = sp.I*(K(h, sp.eye(4))-K(sp.eye(4), h))
    p, g = sp.symbols('p g', real=True)
    L = (M-sp.eye(16)).as_mutable()
    for a, b, m, n, j in product(range(2), repeat=5):
        L[4*(2*a+m)+2*b+n, 4*(2*a+j)+2*b+j] += (i+p*y)[m, n]/2
    L[0, :] = sp.eye(4).reshape(1, 16)
    assert sp.expand(L.det(method="domain-ge")-16*(936*p*p-200*p-10949)) == 0
    state = L.inv(method='DM')[:, 0].reshape(4, 4)
    assert sp.cancel((K(z, i)*state).trace()-R(p)) == 0
    print('stationary determinant and rational response verified')
    vec = K(i, y).reshape(16, 1)
    avg = ((g*sp.eye(16)-M).inv(method='DM')*vec).reshape(4, 4)
    assert sp.cancel(g*(K(z, i)*avg).trace()/4-dwell(g)) == 0
    coefs = []
    for n in range(10):
        coefs.append((K(z, i)*vec.reshape(4, 4)).trace()/(4*sp.factorial(n)))
        vec = M*vec
    assert all(v == 0 for v in coefs[:7])
    print('exponential residence formula and Taylor coefficients verified', coefs)


def checks():
    count = 0
    for p, t in product([-.75, 0., .5, .9], [0., .5, 2., 8., None]):
        d = (value(1, 1, 1, p, t)-value(1, 1, 1, -p, t))/4
        for flag, u in product([1, -1], repeat=2):
            mean = sum(value(flag, u, s, p, t) for s in [-1, 1])/2
            assert abs(mean-2*d*flag*u) < 1e-13
            if t is None:
                assert abs(d-delta(p)) < 1e-13
            count += 1
    print(count, 'transient and stationary signed sector checks')
    # Include both order sectors and trace independent arithmetic digit tags.
    from signclock import weights, f
    for p in [-.5, .5]:
        for flag, j in product([1, -1], range(3)):
            seen = np.zeros(3)
            for u, x, y in product([1, -1], repeat=3):
                # Integrate tagged first output classes conditional on initial signs.
                w = .25*(1+u*f[j])/2
                if x == y:
                    seen += w*weights*(1+x*f)
                else:
                    m = sum(value(flag, u, s, p, None) for s in [-1, 1])/2
                    seen += w*weights*(1+m*f)
            assert norm(seen/weights-1-delta(p)*flag*f*f[j]) < 1e-13
    print('full label mixture and tag removal verified')


if __name__ == '__main__':
    exact()
    checks()
    for p in [-.5, .5]:
        d = delta(p)
        print('polarization, stationary delta, pulse gain, spin and output nats',
              p, d, row(1000, d)[2], binary(p), (cost(d)+cost(-d))/2)
    print('unit exponential residence factor', dwell(Q(1)))
    old = Path(__file__).resolve().parents[3]/'Black_Hole_Information/modular-current/independent.csv'
    with old.open() as infile:
        ref = next(v for v in csv.DictReader(infile) if float(v['s']) == 1000)
    p = -float(ref['mass'])*float(ref['contrast'])
    print('earlier neutral block, pooled p and exponential delta', p, p*dwell(1)/2)
    output = []
    for t in np.linspace(0, 35, 176):
        d = (value(1, 1, 1, .5, t)-value(1, 1, 1, -.5, t))/4
        u = expm(1j*t*generator(1, 1, 1))
        free = np.trace(read@u@k(I, Y)@u.conj().T).real/4
        output.append([t, d, -d, free])
    save('transient', 'time positive negative closed_R', output)
    save('response', 'polarization stationary_delta dwell_delta',
         [[p, delta(p), p*dwell(1)/2] for p in np.linspace(-1, 1, 101)])
