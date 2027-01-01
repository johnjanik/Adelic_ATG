"""Exact overlap graph, neutral susceptibility and undressed order response."""
from itertools import product
from math import factorial, log, prod
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.linalg import expm
from cube import marks, rates, table
from certify import A, L, bcoef

v, r, t = marks
code = [(r, 1, 1, t), (r, 1, t, 1), (1, r, 1, t), (1, r, t, 1)]
words = list(code)
for a, b, c, d in product((1, r), (1, r, v), (1, t), (1, t)):
    if a*b == 1 or c*d == 1 or (a == 1 and b == v and c == t):
        continue
    if (a, b, c, d) not in words:
        words.append((a, b, c, d))
assert len(words) == 13
q = [prod(w)/(r*t) for w in words]
assert all((x == 1) == (i < 4) for i, x in enumerate(q))
edges = []
for i, x in enumerate(words):
    for j, y in enumerate(words):
        if sum(a != b for a, b in zip(x, y)) == 1:
            edges.append((i, j, marks.index(max(q[i]/q[j], q[j]/q[i]))))


def H(coeff):
    h = [[0]*len(words) for _ in words]
    for i, j, k in edges:
        h[i][j] = coeff[k]
    return h


# Y_b = -Y_m, O = Z_c. Both operators vanish outside the code.
J = np.zeros((13, 13), dtype=int)
J[0, 1] = J[2, 3] = 1
J -= J.T
O = np.diag([1, 1, -1, -1]+[0]*9)
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Zc = np.diag([1, -1])
Y = 1j*X@Zc
k = np.kron
G = np.array(H(rates))
E = -np.log(np.array(q, float))


def extract(av, ar, at):
    m = ar*k(X+I, I)+at*k(I, X+I)+np.diag([av, av, at, 0])
    a, b, c, d, g = at/4, at, av/2-at/4, -at/4, ar
    h = k(g*X+c*Zc, I)+d*k(Zc, Zc)+k(I, a*Zc+b*X)
    assert np.max(abs(m-h-np.eye(4)*np.trace(m)/4)) < 1e-19
    return m, (g, c, d, a, b)


def susceptibility():
    for u in (.01, .7, 1., 3., 4., -2.):
        gu = G*np.exp(-1j*u*(E[:, None]-E))
        comm = (G@gu-gu@G)/(2j)
        for i in range(13):
            for j in range(13):
                if q[i] != q[j]:
                    comm[i, j] = 0
        coeff = rates**2*np.sin(u*np.log(np.array(marks, float)))
        m, _ = extract(*coeff)
        assert np.max(abs(comm[:4, :4]-m)) < 1e-19
        assert np.max(abs(comm[:4, 4:])) == 0
    eff = G[:4, 4:]@np.diag(-1/E[4:])@G[4:, :4]
    m, pars = extract(*(rates**2/np.log(np.array(marks, float))))
    assert np.max(abs(eff-m)) < 1e-19
    print('Abel g,c,d,a,b', *[format(z, '.12g') for z in pars])
    print('directed time-one c check')
    a = np.log(np.array(marks, float))
    assert 2*float(rates[0])**2*a[0] < rates[2]**2*(a[2]-a[2]**3/6)
    assert 2*float(rates[0])**2/a[0] < rates[2]**2/a[2]
    return eff


def symbolic():
    x, y, z = sp.symbols('x y z')
    h, m, obs = sp.Matrix(H((x, y, z))), sp.Matrix(J), sp.Matrix(O)
    lead = x*y**3*z**3
    for n in range(1, 10):
        m = (h*m-m*h).applyfunc(sp.expand)
        coeff = sp.I**(n+1)*(obs*m).trace()/(4*factorial(n))
        expected = {7: lead/80, 9: -lead*(43*y*y+86*z*z+28*x*x)/10080}.get(n, 0)
        assert sp.expand(coeff-expected) == 0
    print('symbolic coefficients through degree nine verified')


def certificate():
    h = np.array(H(A), dtype=object)
    R = F(2*max(np.sum(h, axis=1)), L)+F(1, 10**14)
    assert R < 14 and 14**80*10**25 < factorial(80)
    m = J.astype(object)
    a = []
    for n in range(1, 80):
        m = h@m-m@h
        if n < 7:
            assert np.trace(O@m) == 0
        elif n % 2:
            a.append(F((-1)**((n+1)//2)*np.trace(O@m), 4*factorial(n)*L**n))
    b = bcoef(a)
    assert min(b) > F(1, 10000)
    print('order Bernstein min/max', format(float(min(b)), '.12g'), format(float(max(b)), '.12g'))
    table('order-bounds', 'degree taylor bernstein', [[i, float(x), float(y)]
                                                       for i, (x, y) in enumerate(zip(a, b))])


def main():
    assert np.max(np.sum(G != 0, axis=1)) <= 5
    print('states and undirected edges', len(words), len(edges)//2)
    eff = susceptibility()
    symbolic()
    certificate()
    rows = []
    for s in sorted(set(range(0, 3300, 35)) | {140, 500, 1000, 2000, 2960, 3290, 5000}):
        u = expm(1j*s*G)
        contrast = np.trace(O@u@(1j*J)@u.conj().T).real/4
        leak = np.linalg.norm(u[4:, :4], 'fro')**2/4
        base = np.trace(O[:4, :4]@u[:4, :4]@u[:4, :4].conj().T).real/4
        rows.append([s, contrast, leak, base])
        if s in (140, 1000, 2960, 3290, 5000):
            print('order slope, leakage and baseline', s, *[format(z, '.12g') for z in rows[-1][1:]])
        if 140 <= s <= 3290:
            assert contrast > 0
    assert rows[-1][1] < 0
    table('order', 's contrast leakage baseline', rows)
    table('edges', 'i j mark', [[i, j, marks[k0]] for i, j, k0 in edges if i < j])
    # Compare at fixed slow time with exact diagonalization in extended precision.
    import mpmath as mp
    mp.mp.dps = 45
    T = 10**6
    mh = mp.matrix(G.tolist())
    mk = mp.diag(E.tolist())
    target = expm(1j*T*eff)
    for kappa in (1, .2, .05, .01):
        full = mp.expm(mp.j*(mk+kappa*mh)*(mp.mpf(T)/kappa**2))
        direct = np.array(full.tolist(), complex)
        error = np.linalg.norm(direct[:4, :4]-target, 2)
        print('compressed error at coupling', kappa, format(error, '.9g'))
        assert error < .002*kappa


if __name__ == '__main__':
    main()
