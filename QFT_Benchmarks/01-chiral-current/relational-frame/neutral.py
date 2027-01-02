"""Validate the neutral protocol with finite density matrices and exact thresholds."""
import numpy as np
from bell import F, bounds, weights, cosine, mu, J, log


def pair(p, z):
    rho = np.diag(np.array(p, complex))
    rho[0, 3], rho[3, 0] = z, z.conjugate()
    assert np.linalg.eigvalsh(rho)[0] > -1e-14
    return rho


def neutral(p, z, k):
    # Rows of the embedding index A1 B1 A2 B2, columns index A1 B1.
    indices = [4*i+(3-i) for i in range(4)]
    seed = pair(p, z)
    rho = np.kron(seed, seed)[np.ix_(indices, indices)]
    # A single analyzer on the two third arms, acting on the logical coherence.
    rho[0, 3] *= k
    rho[3, 0] *= k
    assert np.allclose(rho, pair([x*y for x, y in zip(p, p[::-1])], k*abs(z)**2))
    return rho/np.trace(rho)


def fusion(rho):
    # Local CNOT at the common node, measure its target and correct last node.
    out = np.zeros((8, 8), complex)
    for m in range(2):
        K = np.zeros((8, 16))
        for n in range(16):
            a, b, c, d = [(n >> i) & 1 for i in (3, 2, 1, 0)]
            if b ^ c == m:
                K[4*a+2*b+(d ^ m), n] = 1
        out += K@np.kron(rho, rho)@K.T
    return out


def test(row):
    w, extra, eta, one, two, vis, chsh, ghz = row
    k = float(cosine(J))
    p = np.array(weights(), float)
    z = float(eta*mu*(weights()[0]-log(F(3, 2))**2*F(253, 2000)))*np.exp(1.1j)
    state = neutral(p, z, k)
    phi = np.array([1, 0, 0, 1])/np.sqrt(2)
    assert abs(phi@state@phi-float(two)) < 1e-10
    v = float(vis)
    code = neutral([.5, 0, 0, .5], .5j*np.sqrt(v/k), k)
    X, Z = np.array([[0, 1], [1, 0]]), np.diag([1, -1])
    T = np.sqrt(1+v*v)
    plus, minus = (Z+v*X)/T, (Z-v*X)/T
    operator = np.kron(Z, plus+minus)+np.kron(X, plus-minus)
    assert abs(np.trace(code@operator)-float(chsh)) < 1.1e-12
    g = np.eye(8)[[0, 7]].sum(axis=0)/np.sqrt(2)
    assert abs(g@fusion(code)@g-float(ghz)) < 1e-12
    if w == 6:
        assert one > F(5029, 10000) and two > F(5084, 10000)
    if w == 7:
        assert one > F(5102, 10000) and two > F(5160, 10000)
        assert chsh > F(20261, 10000) and ghz > F(5131, 10000)
        assert extra+F(1934, 1000) < F(72, 10)
    if w == 'unread':
        assert one > F(5356, 10000) and two > F(5456, 10000)


if __name__ == '__main__':
    for item in bounds():
        test(item)
    print('neutral projection, CHSH and fusion checks passed')
