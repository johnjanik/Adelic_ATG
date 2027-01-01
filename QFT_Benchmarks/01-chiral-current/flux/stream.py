"""Incoming three-record correlation and the 6/5 contact. All information in nats."""
from pathlib import Path
import sys
from math import sin, sqrt, pi, log, log1p
import numpy as np
from scipy.linalg import expm, norm
from crossings import save

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'replenishment'))
from pulse import F, V, Z, coupling, measure, over, show

m = F(6, 5)
r = float(m)
mid = lambda x: float(sum(x)/2)
a = log(5/3)*log(4/3)/(15*36*(pi**2/6)*mid(Z)**2)
freq = mid(coupling(m))
b = mid(over(measure(True, [m]), Z))
j = mid(over(measure(True, [m, 1/m]), Z))
delta = .5


def excess(t, b, j):
    c = (1+1/r)*(b-j)+(1+r)*(b/r-j)
    return c*sin(sqrt(2)*t)**2+(2+r+1/r)*j*sin(2*t)**2/2


def cost(d):
    return a*a*((1+d)*log1p(d)+2*(r-d)*log1p(-d/r)+(r*r+d)*log1p(d/(r*r)))


def binary(z):
    return ((1+z)*log1p(z)+(1-z)*log1p(-z))/2


def clock_debit(t, d, p, overlap):
    # Symmetric transition probabilities on the invariant two-record cell.
    g0, gb, g2 = 1+d, 1-d/r, 1+d/r**2
    dist = lambda x, y: (x-y)*log(x/y)
    B0, B2 = dist(gb, g0), dist(gb, g2)
    return r*(sin(sqrt(2)*t)**2*((p-overlap)*B2+(p/r-overlap)*B0)
              +overlap*(sin(2*t)**2*(B0+B2)/2+sin(t)**4*dist(g0, g2)))


def row(s, d=delta):
    # The reference m=2ra² is the unconditional one-upper probability.
    g = a*a*d*excess(s*freq, b, j)
    mass = 2*r*a*a
    flux = (cost(d)+cost(-d))/2
    assert binary(g) <= mass*binary(g/mass)+1e-30 <= flux+1e-30
    debit = a*a*sum(clock_debit(s*freq, sign*d, b, j) for sign in [-1, 1])/2
    return s, g, g/2, (16/81)*g/2, mass*binary(g/mass), binary(g), flux, debit


def mark_check():
    # A 3-valued record (lower, upper, outside), two replicas of the source.
    mu = np.array([a, r*a, 1-(1+r)*a])
    f = np.array([1, -1/r, 0])
    for d in (delta, -delta, .95, .01):
        base = np.einsum('i,j,k->ijk', [.5, .5], mu, mu)
        h = 1+d*np.einsum('i,j,k->ijk', [1, -1], f, f)
        p = base*h
        for i in range(3):
            assert np.max(abs(p.sum(axis=i)-base.sum(axis=i))) < 1e-15
        value = (cost(d)+cost(-d))/2
        assert abs(np.sum(p*np.log(h))-value) < 1e-21
        for i in range(3):
            # Only proper marginals are product. Single-record swap pays twice
            # the symmetrized divergence to the uncorrelated law.
            pair = np.multiply.outer(p, p)
            swapped = np.swapaxes(pair, i, i+3)
            swap_kl = np.sum(pair*np.log(pair/swapped))
            assert abs(swap_kl-2*np.sum((p-base)*np.log(h))) < 3e-15
    print('proper marginals and replica-swap tests passed')


def matrix_check():
    # Finite shifts with the exact reference ratio r^{-1} at every step.
    I = np.eye(2)
    A = np.array([[0, 0], [1, 0]])
    k = np.kron
    H = np.eye(4)
    H[1:3, 1:3] = np.array([[1, 1], [1, -1]])/sqrt(2)
    count = 0
    for n in [2, 3, 5, 8]:
        w = r**(-np.arange(n))
        w /= sum(w)
        P, J = sum(w[:-1]), sum(w[1:-1])
        B = np.diag(np.exp(1j*np.arange(n-1)/7), -1)
        G = k(k(A, I)+k(I, A), B)
        G += G.conj().T
        blank = np.array([1., r, r, r*r])/(1+r)**2
        ref = k(np.diag(blank), np.diag(w))
        assert norm(G@ref-ref@G) < 1e-15
        for t in [0, .07, .4, 1, 1.4, 2.3, 3.1]:
            U = expm(1j*t*G)
            for d0 in [.01, .5, .95]:
                out = 0
                for flag in [-1, 1]:
                    d = flag*d0
                    law = blank+d*np.array([1, -1, -1, 1])/(1+r)**2
                    state = U@k(np.diag(law), np.diag(w))@U.conj().T
                    initial = k(law, w)
                    debit = sum((initial-np.diag(state).real)*np.log(initial))
                    assert abs(debit-clock_debit(t, d, P, J)/(1+r)**2) < 2e-14
                    out += state/2
                    outer = np.trace(state.reshape(4, n, 4, n), axis1=1, axis2=3)
                    sign = np.diag(H@outer@H).real[1:3]
                    expected = d*excess(t, P, J)/(1+r)**2
                    assert abs(sign[0]-sign[1]-expected) < 3e-15
                    assert abs(sign[1]-law[1]) < 3e-15
                    # SWAP encodes the more likely sign by the prescribed flag.
                    gate = np.eye(8)
                    bad, good = (5, 2) if flag == 1 else (6, 1)
                    gate[[bad, good]] = gate[[good, bad]]
                    data = gate@k(I/2, H@outer@H)@gate.T
                    assert abs(np.trace(data[:4, :4])-.5-flag*expected/2) < 3e-15
                    count += 1
                assert norm(out-ref) < 3e-15
    print(count, 'matrix and comparator checks passed, unflagged middle restored')


if __name__ == '__main__':
    mark_check()
    matrix_check()
    print('arithmetic masses a, b, j and lambda', a, b, j, freq)
    assert 0 < j < b/r
    print('stationary signal, active gain, unconditional gain, branch and pooled KL, input KL, own-clock debit')
    for s in (6, 140, 1000, 3290):
        print(*(f'{z:.12g}' for z in row(s)))
        assert row(s)[1] == -row(s, -delta)[1]
    save('signal', 's excess active_gain total_gain branch_KL pooled_KL input_KL own_clock',
         [row(s) for s in sorted({6, *range(0, 3291, 10)})])
    tau2 = over(measure(False, [F(2)]), V)
    print('trace doubling mass, off-frequency target bound and test error')
    for den in (1, 2, 3):
        print(show(tuple(v/den for v in tau2), 15))
