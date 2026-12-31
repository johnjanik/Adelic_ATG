"""One active flag and two actual marked records, including the null outcomes."""
from math import cos, log, sin
import numpy as np
from scipy.linalg import expm, eigvalsh
from reach import r, u, v, w, q, coupling, one_clock, upper, write
from resources import sine_lower

L = np.zeros((3, 3), complex)
L[0, 1] = 1j
X = np.abs(L + L.conj().T)
Q = np.diag([0., 1.])
raise_flag = np.array([[0., 0.], [1., 0.]])
transfer = np.kron(raise_flag, np.kron(L, L.conj().T))
contact = transfer + transfer.conj().T
upper_flag = np.kron(Q, np.eye(9))
lower_flag = np.eye(2) - Q


def marked(z, fixed, s):
    p = float(one_clock(z, fixed)[1])
    eta = s * float(coupling(z)[1])
    ref = p * np.diag([1., float(z), 0.])
    ref[2, 2] = 1 - np.trace(ref)
    U = expm(1j * eta * X)
    state = U @ ref @ U.conj().T
    delta = p * float(z-1)
    expected = [p + delta*sin(eta)**2, p + delta*cos(eta)**2]
    np.testing.assert_allclose(state.diagonal()[:2], expected, rtol=1e-12)
    np.testing.assert_allclose(np.trace(state @ L), delta*sin(2*eta)/2, rtol=1e-12)
    if s:
        logref = np.diag(np.log(ref.diagonal()))
        entropy = np.trace(state @ (U @ logref @ U.conj().T - logref))
        np.testing.assert_allclose(entropy, delta*log(z)*sin(eta)**2, rtol=2e-7)
        np.testing.assert_allclose(sum(abs(eigvalsh(state-ref)))/2,
                                   delta*abs(sin(eta)), rtol=1e-11)
    return state


def check(alpha, beta, fixed, strength):
    # Free plus contact, observed in the free frame at the same time.
    assert alpha/beta == q
    N = np.diag([0., 1., 0.])
    K = (log(q)*upper_flag + log(alpha)*np.kron(np.eye(2), np.kron(N, np.eye(3)))
         + log(beta)*np.kron(np.eye(6), N))
    assert np.linalg.norm(contact @ K - K @ contact) < 1e-14
    occupied = []
    for sa, sb in [(strength, strength), (0, strength), (strength, 0), (0, 0)]:
        A = marked(alpha, fixed, sa)
        B = marked(beta, fixed, sb)
        state = np.kron(lower_flag, np.kron(A, B))
        eligible = A[1, 1].real * B[0, 0].real
        occupied.append(eligible)
        for t in [.1, 1., 3., 7.]:
            rate = .37
            U = expm(-1j*t*K) @ expm(1j*t*(K + rate*contact))
            result = U @ state @ U.conj().T
            np.testing.assert_allclose(np.trace(upper_flag @ result),
                                       eligible*sin(rate*t)**2, rtol=1e-11)
            # Subtract the identity before tracing to resolve the tiny loss.
            np.testing.assert_allclose(np.trace((U-np.eye(18)) @ state),
                                       eligible*(cos(rate*t)-1), atol=1e-18)
    assert occupied[0] < occupied[1] and occupied[0] > occupied[2]
    return occupied


def main():
    rows = []
    for alpha, beta, fixed in [(r,u,True), (v,w,False)]:
        limit = alpha*beta*one_clock(alpha, fixed)[1]*one_clock(beta, fixed)[1]
        sl, sh = (140, 140) if fixed else (6, 3290)
        a, b = coupling(alpha)
        ratio = 1-(alpha-1)*sine_lower(sl*a, sh*b)**2/alpha
        assert ratio < 1
        print('Upper bounds on eligibility and active / alpha-idle ratio',
              alpha, beta, upper(limit, 18), upper(ratio, 11))
        for s in ([140] if fixed else [6, 140, 3290]):
            occupied = check(alpha, beta, fixed, s)
            assert max(occupied) < limit
            # At s=6 the exact cap differs by less than one binary64 ulp.
            assert occupied[0] / occupied[1] < float(upper(ratio, 11))
            rows.append([alpha, beta, s, *[f'{p:.12g}' for p in occupied],
                         upper(limit,18), upper(ratio,11)])
    write('pair', 'alpha beta s active alpha_idle beta_idle idle cap ratio_cap', rows)
    print('64 joint arithmetic evolutions and marked density tests passed.')


if __name__ == '__main__':
    main()
