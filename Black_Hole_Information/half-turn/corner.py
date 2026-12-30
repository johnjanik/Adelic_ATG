"""The compressed product and the relative cocycle, including the coherent 80-dimensional sector."""
from itertools import combinations
import numpy as np
import sympy as sp
from ports import words, ports, write


def bases():
    A = words()
    C = [ports(a) for a in A]
    d = np.array([[len(a-b) for b in A] for a in A])
    same = np.array([[c == e for e in C] for c in C])
    assert np.array_equal(same,(d == 0)|(d == 3))
    return A,C,d,same


def exact():
    A,C,d,same = bases()
    x = sp.symbols('x')
    assert sp.expand((1-x**3)*(1+3*x)-(1+x**3)*(1-x)-2*x*(2-x*x-x**3)) == 0
    P, I = sp.ones(4)/4, sp.eye(4)
    H = I-2*P
    counts = {}
    for i,j in combinations(range(20),2):
        k = len(set(C[i])&set(C[j]))
        delta = int(d[i,j])
        counts[delta,k] = counts.get((delta,k),0)+1
        assert (delta,k) in [(1,2),(1,3),(2,2),(2,3),(3,4)]
        if same[i,j]:
            continue
        E = sp.Matrix([[int(u == v) for v in C[j]] for u in C[i]])
        B = (1-x)*E+4*x*P
        assert P*E*P == sp.Rational(k,4)*P
        assert sp.simplify(P*B*P-(4*x+(1-x)*k/4)*P) == sp.zeros(4)
        assert sp.simplify(H*B-B*H-(1-x)*(H*E-E*H)) == sp.zeros(4)
        assert (H*E-E*H).rank() == 2
    assert sum(counts.values()) == 190
    write('pairs','d overlap pairs',[[a,b,n] for (a,b),n in sorted(counts.items())])
    print('The ten partner lists identify precisely the complementary word pairs.')
    print('All 180 distinct-list pairs satisfy the top projection and overlap identities.')


def matrices(x, mode):
    A,C,d,same = bases()
    blocks = np.ones_like(same)
    R = x**d
    if mode == 'lists':
        blocks = same
    if mode == 'words':
        blocks = np.eye(20)
    if mode == 'partial':
        blocks = same.copy()
        merged = np.logical_or(same[0],same[1])
        blocks |= np.outer(merged,merged)
    if mode == 'trace':
        R = np.eye(20)
    if mode == 'pivot':
        bits = np.array([0 in a for a in A])
        blocks = bits[:,None] == bits[None,:]
    ids = np.array(C).reshape(-1)
    E = np.equal.outer(ids,ids)
    M = np.kron(R*blocks,np.ones((4,4)))
    T = M*((1-x)*E+x)/80
    L = M*E/80
    assert abs(np.trace(T)-1) < 1.e-12 and abs(np.trace(L)-1) < 1.e-12
    return T,L


def power(Y,t):
    eig, U = np.linalg.eigh(Y)
    assert eig[0] > 0
    return (U*np.exp(1j*t*np.log(eig)))@U.T


def diagnostics():
    rows = []
    for x in (.001,.01,.05,.2,.5,.8):
        omega = np.log1p(4*x/(1-x))
        for kind in ('full','pivot','partial','lists','words','trace'):
            T,L = matrices(x,kind)
            for phase in (.5,1.):
                t = np.pi*phase/omega
                V,Q = power(T,t),power(L,t)
                U = V@Q.conj().T
                Z = np.exp(1j*t*np.log1p(-x))
                G = np.eye(4)+(np.exp(1j*np.pi*phase)-1)*np.ones((4,4))/4
                target = Z*np.kron(np.eye(20),G)
                normerr = np.linalg.norm(U-target,2)
                stay = np.sum(abs(U.reshape(20,4,20,4)[np.arange(20),:,np.arange(20),0])**2,axis=1)
                loss = abs(1-stay.mean())
                if kind in ('words','lists','trace'):
                    assert normerr < 2.e-10 and loss < 1.e-11
                else:
                    assert normerr > .1 and loss > .00001
                rows.append([x,kind,phase,*(f'{z:.10g}' if z > 1.e-10 else '0' for z in (normerr,loss))])
    write('cocycles','x data_blocks fraction_of_half_turn operator_error mean_word_change',rows)
    print(len(rows),'relative cocycles tested on the 80-dimensional corner.')


def information():
    A,C,d,same = bases()
    Z = np.diag([1 if 0 in a else -1 for a in A])
    W = (d == 1)&(np.outer(Z.diagonal(),Z.diagonal()) < 0)
    assert not np.any(W & same)
    def cost(R):
        lam,U = np.linalg.eigh(R)
        log = (U*np.log(lam))@U.T
        return np.trace(R@(log-Z@log@Z))
    rows = []
    for x in (.001,.01,.05,.1,.2,.5,.8):
        R = x**d/20
        out = 2*x**3*np.arctanh(x**3)
        assert abs(cost(R*same)-out) < 1.e-13
        a = cost(R)
        assert a > out
        rows.append([x,*[f'{v:.12g}' for v in (a,out,out/a,np.pi/np.log1p(4*x/(1-x)))]])
    write('entropy','x original_nats restricted_nats fraction first_time',rows)
    print('Seven entropy tests confirm which pivot coherences would be lost by reading the list.')


if __name__ == '__main__':
    exact()
    diagnostics()
    information()
