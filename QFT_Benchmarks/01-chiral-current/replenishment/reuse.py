"""Two successive uses of the *same* middle arm, then an independent neutral contact."""
from math import sin, cos, log, pi, sqrt, atanh, hypot, log1p
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm, norm
from pulse import F, V, Z, measure, over, coupling, show, moments, minus, ln, report

I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z0 = np.diag([1, -1])
A = (X-1j*Y)/2
k = np.kron
r = F(6, 5)
mid = lambda v: float(sum(v)/2)
a = log(5/3)*log(4/3)/(15*36*(pi**2/6)*mid(Z)**2)
b = mid(over(measure(False, [r]), V))
j = mid(over(measure(False, [r, 1/r]), V))
lam = mid(coupling(r))


def check_reuse():
    # In finite tests b,j refer to the domain and intersection for the test shift.
    rng = np.random.default_rng(26)
    count = 0
    for n in [2, 3, 5, 9]:
        B = np.diag(np.exp(1j*rng.normal(size=n-1)), -1)
        P = B.conj().T@B
        Q = B@B.conj().T
        d = np.trace(P).real/n
        f = np.trace(P@Q).real/n
        G = k(A, B)
        G += G.conj().T
        p = np.diag([1., float(r)])/(1+float(r))
        state = k(k(p, p), np.eye(n)/n)
        H = k(k(A, I)+k(I, A), B)
        H += H.conj().T
        for t in np.linspace(-3, 3, 23):
            W = k(I, expm(1j*t*G))
            U = W@W.reshape(2, 2, n, 2, 2, n).transpose(1, 0, 2, 4, 3, 5).reshape(4*n, 4*n)
            pair = np.trace((U@state@U.conj().T).reshape(4, n, 4, n), axis1=1, axis2=3)
            expected = ((float(r)-1)/(float(r)+1))**2*sin(t)**2*cos(t)*(d-(1-cos(t))*f)
            assert abs(np.trace(k(A.conj().T, A)@pair)-expected) < 2e-15
            assert norm(pair-np.diag(pair.diagonal())) < sqrt(2)*abs(expected)+2e-14
            skew = (float(r)-1)/(float(r)+1)*sin(t)**4*(d-f)
            assert abs(pair[1, 1]-pair[2, 2]-skew) < 2e-15
            weight = (2*float(r)+(float(r)-1)**2*(2*sin(t)**2*d-sin(t)**4*(d+f)))/(1+float(r))**2
            assert abs(pair[1, 1]+pair[2, 2]-weight) < 2e-15
            rot = expm(1j*t*H)
            sym = np.trace((rot@state@rot.conj().T).reshape(4, n, 4, n), axis1=1, axis2=3)
            excess = ((float(r)-1)/(float(r)+1))**2*((d-f)*sin(sqrt(2)*t)**2+f*sin(2*t)**2/2)
            assert abs(sym[1, 2]-excess/2) < 2e-15
            assert abs(sym[1, 1]-sym[2, 2]) < 2e-15
            assert abs(sym[1, 1]-sym[1, 2]-p[0, 0]*p[1, 1]) < 2e-15
            count += 1
    print(count, 'shared-middle tests with overlapping source and target')


def entropy(z):
    return (z*atanh(z)+.5*log1p(-z*z))/log(2)


def contact(u):
    return u*(k(X, I)+k(Z0, X))-k(X, Z0)


def direction():
    count = 0
    for u in [1., sqrt(2)]:
        for t in np.linspace(-pi/2, pi/2, 51):
            H = contact(u)
            U = expm(1j*t*H)
            R = k(I, Z0)
            W = expm(1j*t*R@H@R)
            assert norm(abs(U)-abs(W)) < 1e-13
            for sign, gate in [(1, U), (-1, W)]:
                eff = gate.conj().T@k(Z0, I)@gate
                red = np.trace(eff.reshape(2, 2, 2, 2), axis1=0, axis2=2)/2
                assert norm(red+sign*Y*sin(2*t)*sin(sqrt(2)*u*t)**2) < 1e-13
                count += 1
    U = expm(1j*pi/4*contact(sqrt(2)))
    assert norm(U@k(I, -Y)@U.conj().T-k(Z0, I)) < 1e-14
    assert norm(U@k(I, Z0)@U.conj().T-k(Y, Y)) < 1e-14
    print(count, 'real contact tests and full-transfer identities')
    src = Path(__file__).resolve().parents[3]/'Black_Hole_Information/modular-current/independent.csv'
    with src.open() as f:
        row = next(x for x in csv.DictReader(f) if float(x['s']) == 1000)
    prob, z, t = [float(row[key]) for key in ['mass', 'imbalance', 'contrast']]
    print('odd contact at 1000, shift, input bits, visible flagged bits, pooled bits')
    print(*(f'{x:.10g}' for x in [prob*t/2, prob*entropy(hypot(z, t)),
                                   prob*entropy(t), entropy(prob*t)]))


if __name__ == '__main__':
    mt, mz = moments()
    report('integrated energy', minus(mz, mt))
    c = ln(Z[0]/V[1])[0], ln(Z[1]/V[0])[1]
    report('middle entropy loss', minus(mz, c))
    hold = (log(2)+log(1.5)/3+log(4/3)/12)/mid(Z)/(pi**2/6)
    print('squarefree hold, outer mass, middle domain, overlap', hold, a, b, j)
    print('6/5 coupling bounds', show(coupling(r), 20))
    assert 3290*coupling(r)[1] < F(3, 2) and b > j > 0
    check_reuse()
    direction()
    with open('emission.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['s', 'coherence', 'skew', 'mass', 'information_bits', 'bright_excess', 'simultaneous_bits'])
        for s in sorted({6, 140, *range(0, 3291, 10)}):
            t = s*lam
            L = a*a*(float(r)-1)**2*sin(t)**2*cos(t)*(b-(1-cos(t))*j)
            assert L > 0 or s == 0
            z, u = float(r), sin(t)**2
            gap = a*a*(z*z-1)*u*u*(b-j)
            mass = a*a*(2*z+2*(z-1)**2*u*b-(z-1)**2*u*u*(b+j))
            price = mass*entropy(hypot(2*L, gap)/mass)
            bright = a*a*(z-1)**2*((b-j)*sin(sqrt(2)*t)**2+j*sin(2*t)**2/2)
            total = 2*z*a*a+bright
            simultaneous = total*entropy(bright/total)
            w.writerow([s, *(f'{x:.13g}' for x in [L, gap, mass, price, bright, simultaneous])])
            if s in (6, 140, 1000, 3290):
                print('emission', s, *(f'{x:.10g}' for x in [L, gap, mass, price, bright, simultaneous]))
