"""Return after one unobserved outcome followed by a calibrated second pulse."""
import numpy as np
from conjugation import shifts
from centers import data
from rigidity import write


def trial(t, choice, origin):
    L = shifts()
    I = L[0]
    J = 2*I[:, [origin]]@I[[origin], :]-I
    a, b = (1-3*t*t)/(1+3*t*t), 2*t/(1+3*t*t)
    q = a*a
    labels, D, z = data(3)
    common = (z[1:] != z[0]).astype(int)
    assert np.min(common.T@common) >= 1
    base = np.eye(6)
    v = base[0]
    returns, hidden = [], []
    for j, A in enumerate(labels):
        S = np.where(common[:, j])[0]+1
        U = a*I+b*L[S].sum(axis=0)
        u = v if choice in ('clean','recorded') or z[0,j] == 1 else base[1]
        targets = [v if choice in ('clean','silent') else
                   (base[k] if choice == 'recorded' else u) for k in S]
        state = np.outer(a*I[:,origin], u)
        for k, w in zip(S, targets):
            state += np.outer(b*L[k, :, origin], w)
        final = (U@J@state)[origin, :]
        assert np.allclose(final, q*u+b*b*sum(targets))
        deficit = q*b*b*sum(np.linalg.norm(u-w)**2 for w in targets)
        deficit += b**4*sum(np.linalg.norm(w-y)**2 for k,w in enumerate(targets) for y in targets[k+1:])
        returns.append(final@final)
        hidden.append(u)
        assert abs(1-returns[-1]-deficit) < 1.e-13
    C = np.array(hidden)@np.array(hidden).T
    if choice != 'common':
        assert np.max(1-C) <= 6*(1-min(returns))/(q*(1-q))+1.e-10
    if choice == 'recorded':
        assert np.allclose(returns, q*q+3*b**4)
    if choice == 'common':
        assert np.allclose(returns, 1) and C.min() == 0
    peak = np.linalg.eigvalsh((.2**D)*C/len(C))[-1]
    return [format(v,'.11g') for v in (q, min(returns), max(returns), peak)]


if __name__ == '__main__':
    rows = []
    for t in [1/3, 1/2, .1]:
        for choice in ('clean', 'recorded', 'silent', 'common'):
            r = [trial(t,choice,i) for i in range(8)]
            assert len({tuple(x) for x in r}) == 1
            rows.append([choice]+r[0])
    write('echo','memory q min_return max_return silent_peak', rows)
    print('1920 calibrated second pulses. Variance and common-port bounds verified.')
    print('A record shared by every branch passes the return test and lowers the peak.')
