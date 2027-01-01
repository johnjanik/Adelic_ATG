"""A time-ordered preparation with one polarized qubit, one spare and pair gates."""
from math import pi, asin, acos, sin
import numpy as np
from scipy.linalg import block_diag, norm
from signclock import f, a, r
from stream import binary
from crossings import save

X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])
I = np.eye(2)
W = np.eye(18).reshape(3, 3, 2, 18).transpose(1, 0, 2, 3).reshape(18, 18)
active = np.kron(np.diag([1., 1., 0.]), np.eye(3))
projection = np.kron(active, (I-Z)/2)


def phase(u):
    return np.eye(18)+(np.exp(1j*pi*u)-1)*projection


def exchange(t):
    return np.cos(t)*np.eye(18)+1j*np.sin(t)*W


def rot(axis, theta):
    return np.cos(theta/2)*I-1j*np.sin(theta/2)*axis


def control(a0, bias, flag, z):
    mu = np.array([a0, r*a0, 1-(1+r)*a0])
    ref = np.diag(np.kron(np.kron(mu, mu), [.5, .5]))
    inp = np.kron(np.kron(np.diag(mu), np.diag(mu)), (I+bias*Z)/2)
    flip = np.kron(np.eye(9), I if flag > 0 else X)
    operators = [flip, np.kron(np.eye(9), rot(Y, pi/2)),
                 block_diag(*(rot(Y, -asin(x)) for x in f for y in f)),
                 block_diag(*(rot(Y, asin(y)) for x in f for y in f)),
                 np.kron(np.eye(9), rot(X, acos(z)))]
    units = np.eye(18)
    for op in operators:
        units = op@units
    initial = units@inp@units.conj().T
    for i, x in enumerate(f):
        for j, y in enumerate(f):
            start = 2*(3*i+j)
            state = initial[start:start+2, start:start+2]/(mu[i]*mu[j])
            assert abs(np.trace(state@Z)-bias*flag*sin(asin(x)-asin(y))*z) < 3e-15
    count = 0
    def test(U, d):
        rho = U@inp@U.conj().T
        out = np.trace(rho.reshape(3, 6, 3, 6), axis1=1, axis2=3)
        expected = mu*(1+flag*d*z*f)
        assert norm(U@ref@U.conj().T-ref) < 4e-15
        assert norm(out-np.diag(expected)) < 4e-15
        assert max(abs(np.diag(out)/mu-1-flag*d*z*f)) < 2e-14
    for v in np.linspace(0, 1, 9):
        test(phase(-v)@units, 0)
        test(exchange(-v*pi/4)@phase(-1)@units, 0)
        test(phase(v)@exchange(-pi/4)@phase(-1)@units, 0)
        test(exchange(v*pi/4)@phase(1)@exchange(-pi/4)@phase(-1)@units,
             mu[2]*bias*sin(v*pi/2))
        count += 4
    return count


if __name__ == '__main__':
    p = 1-(1+r)*a
    b = .5/p
    count = sum(control(u, bias, flag, z) for u in [a, .13] for bias in [b, -b, .71, 0.]
                for flag in [1, -1] for z in f)
    print(count, 'pair-gate matrix checks with two different outer laws')
    print('spare complement, required polarization, input nats', p, b, binary(b))
    save('coherent', 'last_angle positive_delta negative_delta',
         [[v, p*b*sin(2*v), -p*b*sin(2*v)] for v in np.linspace(0, pi/4, 101)])
