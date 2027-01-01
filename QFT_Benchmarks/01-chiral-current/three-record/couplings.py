"""Sign for arbitrary real couplings. Exact polynomial checks plus direct resolvents."""
import sympy as sp
import numpy as np
from autonomous import k, X, Y, Z, I, read


def symbolic():
    a, b, c, d, g = sp.symbols('a b c d g', real=True)
    x, z, i = sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1), sp.eye(2)
    y = sp.I*x*z
    K = sp.kronecker_product
    h = K(g*x+c*z, i)+d*K(z, x)+K(i, a*x+b*z)
    S = a*a+b*b+c*c+d*d+g*g
    M = (a*a+b*b)*(c*c+g*g)+d*d*(a*a+c*c)
    assert sp.expand((h*h).trace()-4*S) == 0
    assert sp.expand((h**4).trace()-4*S*S-16*M) == 0
    derivative = K(i, y)
    coeff = 256*a*b*c*d*d*g*g
    for n in range(12):
        obs = (K(z, i)*derivative).trace()/4
        target = coeff*{7: -7, 9: 96*S, 11: -176*(5*S**2+M)}.get(n, 0)
        assert sp.expand(obs-target) == 0
        if n < 11:
            derivative = (sp.I*(h*derivative-derivative*h)).applyfunc(sp.expand)
    print('general Hamiltonian moments and all derivatives through order 11 verified')


if __name__ == '__main__':
    symbolic()
    rng = np.random.default_rng(173)
    residuals = []
    for _ in range(500):
        a, b, c, d, g = rng.uniform(-2, 2, 5)
        rate = rng.uniform(.2, 3)
        H = k(g*X+c*Z, I)+d*k(Z, X)+k(I, a*X+b*Z)
        L = 1j*(k(H, np.eye(4))-k(np.eye(4), H))
        res = np.linalg.solve(rate*np.eye(16)-L, k(I, Y).ravel()).reshape(4, 4)
        observed = rate*np.trace(read@res)/4
        S = a*a+b*b+c*c+d*d+g*g
        M = (a*a+b*b)*(c*c+g*g)+d*d*(a*a+c*c)
        vals = np.linalg.eigvalsh(H)
        denom = np.prod([rate**2+(x-y)**2 for j, x in enumerate(vals) for y in vals[:j]])
        pred = -256*rate*a*b*c*d*d*g*g*(7*rate**4+16*S*rate**2+16*(S**2-3*M))/denom
        residuals.append(abs(observed-pred))
    print('500 Laplace comparisons, maximum absolute residual', max(residuals))
    assert max(residuals) < 1e-13
