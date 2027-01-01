"""Independent finite tests of the local-generator obstruction and the clock price."""
import numpy as np
from scipy.linalg import norm
from scipy.integrate import quad
from math import cosh, pi, log, sqrt, cos, atanh
from signclock import weights, f
from stream import cost

I = np.eye(2)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1., -1.])
k = np.kron
rng = np.random.default_rng(12519)


def comm(A, B):
    return A@B-B@A


def lindblad(v, x):
    a = v.conj().T@v
    return v@x@v.conj().T-(a@x+x@a)/2


def test():
    # All proper reductions of rho and sigma agree; rho need not commute with sigma.
    p = [np.diag([x, 1-x]) for x in rng.uniform(.26, .74, 3)]
    sigma = k(p[0], k(p[1], p[2]))
    w = sum(rng.normal()*k(x, k(y, z)) for x in [X, Y, Z]
            for y in [X, Y, Z] for z in [X, Y, Z])
    rho = sigma+.7*min(np.diag(sigma))*w/norm(w, 2)
    assert norm(comm(rho, sigma)) > 1e-10
    random = lambda: (rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4)))/4
    jumps = [k(random(), I), k(I, random())]
    H = np.diag(rng.normal(size=8))
    L = lambda s: sum(lindblad(v, s) for v in jumps)-1j*comm(H, s)
    r, R = np.linalg.eigh(rho)
    p, P = np.linalg.eigh(sigma)
    lr = (R*np.log(r))@R.conj().T
    ls = np.diag(np.log(np.diag(sigma)))
    s = np.diag(sigma)
    m, n = np.broadcast_arrays(s[:, None], s[None, :])
    dl = np.divide(np.log(m)-np.log(n), m-n, out=1/m, where=m!=n)
    assert abs(np.trace(rho@(dl*L(sigma)))) < 1e-12
    der = np.trace(L(rho)@(lr-ls)).real

    def loss(u):
        v = P@((P.conj().T@R)/(p[:, None]/r[None, :]+u))@R.conj().T
        assert norm(sigma@v+u*v@rho-rho) < 1e-13
        val = 0
        for j in jumps:
            a = comm(j, v.conj().T)
            b = comm(j, v)
            val += np.trace(sigma@a.conj().T@a)+u*np.trace(rho@b.conj().T@b)
        return val.real
    integral = quad(loss, 0, np.inf, epsabs=1e-10, epsrel=1e-10)[0]
    assert abs(der+integral) < 1e-10 and der < 0
    return abs(der+integral)


if __name__ == '__main__':
    print('24 noncommuting entropy derivatives, maximum absolute residual', max(test() for _ in range(24)))
    # Noncommuting overlap in M2 direct sum M2, identical pair moments in both sectors.
    for sign in (1, -1):
        a = [X, Y, sign*Z]
        assert norm(-1j*a[0]@a[1]@a[2]-sign*I) == 0
        assert all(np.trace(a[i]@a[j]) == 2*(i == j) for i in range(3) for j in range(3))
    print('central chirality, all Pauli pair moments checked')
    for d in [.01, .25, .5, .9]:
        value = 0
        for x, u in zip(f, weights):
            for y, v in zip(f, weights):
                z = d*x*y
                if z:
                    val = quad(lambda t: 2*(1-cos(2*t*atanh(z)))/cosh(pi*t), 0, 18,
                               epsabs=1e-13, epsrel=1e-13)[0]
                    assert abs(val-(1-sqrt(1-z*z))) < 3e-14
                    value += u*v*val
        D = (cost(d)+cost(-d))/2
        assert log(2)*value <= D <= value
        print('clock defect and total price', d, value, D)
