"""Independent matrix checks and a transverse section for illustration.
The exhaustive all-mark inequalities are in series.py and exclusion.py.
"""
import csv
from math import gcd, log, pi
from fractions import Fraction as F
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from series import LAMBDA, R, v3, coupling, integral

lam = float(LAMBDA[0])
S = 140
a = 2*S*lam
phi = np.exp(2j*pi*np.arange(64)/64)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
eye = np.eye(2)
seed = np.diag([8., 18.])/13
mu = -5/13


def save(name, keys, data):
    with open(name+".csv", "w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(keys.split())
        for row in data:
            out.writerow([format(float(z), ".11g") for z in row])


def at_root(z, s=S):
    return (z*z+np.cos(2*s*lam*np.sqrt(1+z*z)))/(1+z*z)


def rho(F0, z, s=S):
    # Direct SU(2) evolution of each fibre, then arithmetic mean.
    u = F0+phi
    h = np.einsum("ji,jkl->ikl", [u.real, u.imag, z*np.ones_like(u.real)], pauli)
    w, b = np.linalg.eigh(h)
    U = (b*np.exp(1j*s*lam*w[:, None, :]))@b.conj().transpose(0, 2, 1)
    before = U@seed@U.conj().transpose(0, 2, 1)
    assert np.max(abs(np.linalg.eigvalsh(before)-np.diag(seed))) < 5e-14
    return np.mean(before, axis=0)


def logm(M):
    eig, v = np.linalg.eigh(M)
    return (v*np.log(eig))@v.conj().T


def components(M):
    return np.einsum("jab,ba->j", pauli, M).real/2


def modular_columns():
    # Two inactive addresses in a single measured matrix unit, 7:5.
    assert F(7, 12)*F(3, 2)+F(5, 12)*F(9, 5) == F(13, 8)
    for f, z in [(0, .06725), (.1+.7j, -.24), (3, .48)]:
        d = rho(f, z)
        M = np.zeros((3, 3), complex)
        M[:2, :2] = d
        M[2, 2] = 1
        L = logm(M)
        for t in (-1, .73, 9):
            col = np.zeros((3, 3), complex)
            col[:2, 2] = [1+.1j, -.3j]
            u = expm(1j*t*L)
            assert np.allclose((u@col@u.conj().T)[:2, 2], expm(1j*t*logm(d))@col[:2, 2])
    print("density spectrum before omission and observable TT columns checked")


def harmonics(n=64):
    # Illustrative slice with every centred angle other than theta_3 zero.
    coeff = np.zeros(8)
    for i in range(2, n+1):
        for j in range(1, i):
            k = v3(i)-v3(j)
            if not k or gcd(i, j) != 1:
                continue
            q = F(i, j)
            c = 2*float(coupling(q)[0])/lam*np.sin(log(R)*log(q))
            coeff[abs(k)] += np.sign(k)*c
        integral.cache_clear()
    return lambda u: np.sin(np.arange(len(coeff))*u)@coeff


def matrix(k, zfun):
    alpha, beta, v = k
    return logm(rho(1+np.exp(1j*alpha)+np.exp(1j*beta), zfun(v)))


def winding(k0, zfun, radius=.01, n=12):
    # Oriented solid angle on a subdivided octahedron about a node.
    vec = np.r_[np.eye(3), -np.eye(3)]
    faces = []
    for i in [0, 3]:
        for j in [1, 4]:
            for k in [2, 5]:
                face = vec[[i, j, k]]
                faces.append(face if np.linalg.det(face) > 0 else face[::-1])
    cache = {}

    def project(pt):
        key = tuple(pt)
        if key not in cache:
            p = components(matrix(k0+radius*pt/np.linalg.norm(pt), zfun))
            cache[key] = p/np.linalg.norm(p)
        return cache[key]

    def area(x, y, z):
        a1, b1, c1 = map(project, [x, y, z])
        return 2*np.arctan2(np.linalg.det([a1, b1, c1]), 1+a1@b1+a1@c1+b1@c1)

    total = 0
    for x, y, z in faces:
        u, v = y-x, z-x
        for i in range(n):
            for j in range(n-i):
                p = n*x+i*u+j*v
                total += area(p, p+u, p+v)
                if i+j < n-1:
                    total += area(p+u, p+u+v, p+v)
    return total/(4*pi)


def main():
    modular_columns()
    critical = pi/(4*lam)
    r0 = brentq(at_root, .06, .075)
    print("threshold and root", format(critical, ".12f"), format(r0, ".12f"))
    for s in (139.8, critical, S):
        for z in (0., r0, .5):
            assert abs(components(rho(0, z, s))[2]/mu-at_root(z, s)) < 2e-14
    zfun = harmonics()
    step = 1e-5
    rows = []
    for sign in (1, -1):
        for z in (r0, -r0):
            for j in (0, 1):
                v = brentq(lambda u: zfun(u)-z, pi*(j-.5), pi*(j+.5))
                k = np.array([sign*2*pi/3, -sign*2*pi/3, v])
                assert np.linalg.norm(matrix(k, zfun)) < 1e-12
                deriv = [(matrix(k+step*e, zfun)-matrix(k-step*e, zfun))/(2*step)
                         for e in np.eye(3)]
                assert max(abs(np.trace(H)) for H in deriv) < 1e-9
                J = np.array([components(H) for H in deriv]).T
                det = np.linalg.det(J)
                degree = winding(k, zfun)
                assert abs(degree-np.sign(det)) < 1e-8 and abs(det) > 4.6e-7
                rows.append([sign, z, v, det, round(degree), *np.linalg.svd(J, compute_uv=False)])
                if len(rows) == 1:
                    centre, tangent = k, J
    assert sum(row[4] for row in rows) == 0
    print("eight degrees checked by oriented solid angles, total zero")
    save("nodes", "pair_sign z x3 det degree speed1 speed2 speed3", rows)
    kappa = np.array([.64, -.27, .75])
    target = expm(1j*np.einsum('j,jkl->kl', tangent@kappa, pauli))
    out = []
    for L in [8, 16, 32, 64, 128, 256, 512, 1024, 2048]:
        U = expm(1j*L*matrix(centre+kappa/L, zfun))
        err = np.linalg.norm(U-target, 2)
        out.append([L, err, L*err])
    assert 1.99 < out[-2][1]/out[-1][1] < 2.01
    save("packet", "scale error scaled_error", out)
    print("propagator error at L=2048", format(out[-1][1], ".9g"))
    save("threshold", "z before critical after",
         [[z, *(at_root(z, s) for s in (139.8, critical, S))] for z in np.linspace(-.12, .12, 241)])


if __name__ == "__main__":
    main()
