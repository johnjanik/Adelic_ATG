"""Independent finite matrix tests. Only edge.py and budget.py certify bounds."""
from itertools import product
from math import prod
import numpy as np
from scipy.linalg import expm
from budget import schedule, xmax
from edge import F, LEVELS
from energy import coupling

I = np.eye(2)
J = np.array([[0,-1],[1,0]])
X = np.array([[0,1],[1,0]])
Z = np.diag([1,-1])
signs = tuple(product((-1,1),repeat=6))


def same(x,y):
    np.testing.assert_allclose(x,y,atol=2e-12,rtol=2e-12)


def direct():
    # Irregular ordered labels, including additional levels at both ends.
    # Use a synthetic real symmetric pulse with no arithmetic sparsity.
    rng = np.random.default_rng(3185)
    d = np.array([.97,1,1.01,1.2,1.5,1.79,1.8,1.81])
    m = len(d)
    masks = [[0,1],[5,6,7],[1,2],[4,5,6,7],[0,1,2],[6,7]]
    masks = np.array([[j in h for j in range(m)] for h in masks])
    A, T = [np.diag(v.astype(float)) for v in (masks[::2].all(0), masks[1::2].all(0))]
    Q = np.diag(masks[1].astype(float))
    P = np.eye(m)-Q
    G = rng.normal(size=(m,m))
    W = expm(.27j*(G+G.T))
    R = W@np.diag(d/sum(d))@W.conj().T
    for t in (0,.41):
        U = W@np.diag(d**(1j*t))@W.conj().T
        Qt = U.conj().T@Q@U
        E = Qt-Q
        for theta in (np.pi/2,.21):
            out = np.zeros_like(R)
            mean = 0.
            for sig in signs:
                chi = prod(sig)
                H = np.diag(np.prod(np.where(masks, np.array(sig)[:,None], 1),axis=0))
                rho = H@R@H
                out += chi*rho/64
                # Chronological experiment including a real pointer, then
                # partial trace. No diagonalization of the pointer here.
                c,s = np.cos(theta),np.sin(theta)
                after = np.kron(P,I)+np.kron(Q,c*I+chi*s*J)
                K = after@np.kron(U,I)@after.T
                loss = np.trace(rho@E@E)
                herm = P@E@Q+Q@E@P+c*(P@E@P+Q@E@Q)
                alpha = 1-2*s*s*loss+2j*chi*s*np.trace(rho@herm)
                mean += alpha.imag/64
                for v in ((I+Z)/2,(I+.5*X-.3*Z)/2,I/2):
                    joint = K@np.kron(rho,v)@K.conj().T
                    state = np.trace(joint.reshape(m,2,m,2),axis1=0,axis2=2)
                    same(np.trace(state@(Z+1j*X)),alpha*np.trace(v@(Z+1j*X)))
                    if np.array_equal(v,I/2):
                        same(state,I/2)
            filtered = A@R@T+T@R@A
            same(out,filtered)
            same(mean,2*s*np.trace(filtered@Qt))
            if t:
                assert abs(mean)>1e-6
    print('Direct pointer trace, extra levels, 64 masks, mixed state and zero delay passed')


def independent_grid():
    import csv
    with open('edge.csv') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 17*33
    G = np.array([[float(sum(coupling(max(a/b,b/a)))/2) if a!=b else 0
                   for a in LEVELS] for b in LEVELS])
    D = np.diag(list(map(float,LEVELS)))
    H = np.diag(np.log(np.diag(D)))
    for r in rows:
        s, t = int(r['four_s'])/4, int(r['thirtytwo_t'])/32
        W = expm(1j*s*G)
        R = W@D@W.conj().T
        L = W@H@W.conj().T
        U = expm(1j*t*L)
        v = U[3,0]/t if t else 1j*L[3,0]
        rate = 2*(v*U[3,3].conjugate()*R[0,3]).real
        assert float(r['lower'])-1e-14 < rate < float(r['upper'])+1e-14
    print('Independent matrix exponentials at 561 signed grid points passed')


def discrete_pointer():
    for L in [4,8,16,32]:
        S = np.roll(np.eye(L),1,axis=0)
        theta = 2*np.pi/L
        y = theta*np.arange(L)
        V = np.stack([np.cos(y),np.sin(y)],1)*np.sqrt(2/L)
        same(S@V,V@(I*np.cos(theta)+J*np.sin(theta)))
        pad = 168
        e = np.eye(1,L+pad).ravel()
        for vec in (V[:,0], V.sum(axis=1)/np.sqrt(2)):
            u = np.pad(vec,(0,pad))
            w = (e-u)/np.linalg.norm(e-u)
            # Small mesh for testing the exact base-four completion.
            h = 30
            a = [int(x*2**h) for x in w[:L]]
            rem = 4**h-sum(x*x for x in a)
            assert 0 <= rem < 4**h
            for j in range(h):
                a.extend([2**j]*((rem//4**j)%4))
            a.extend([0]*(L+pad-len(a)))
            assert sum(x*x for x in a)==4**h
            v = np.array(a)/2**h
            assert np.linalg.norm(e-2*v*v[0]-u) < .001
        assert np.linalg.matrix_rank(np.stack([np.linalg.matrix_power(S,k).ravel()
                                              for k in range(L)]))==L
    print('Real Fourier plane, dyadic completions and cyclic cuts passed')


def rational_restriction():
    # Exact two-copy test for four independent contacts and one meter.
    # Represent Q(i) by rational pairs. Lift *after* grouping copies by site.
    def mul(x,y):
        a,b = x
        c,d = y
        return (a*c-b*d,a*d+b*c)
    def powers(xs):
        z = (F(1),F(0))
        for x in xs:
            z = mul(z,x)
        return z
    r = 5
    points = range(r+1)
    weights = []
    for k in points:
        weights.append(powers([(F(-j,k-j),F(1,k-j)) for j in points if k!=j])[0])
    rng = np.random.default_rng(2025)
    for _ in range(60):
        # At site 4 pick either the diagonal or (1,0) entry of each rotation.
        u = rng.integers(-1,2,size=(2,r-1)).tolist()
        b = rng.integers(0,2,size=2).tolist()
        def phase(v):
            return (F(3,5),F(4*v,5)) if v else (F(1),F(0))
        true = prod(powers(map(phase,h))[j] for h,j in zip(u,b))
        value = 0
        for h in product((-1,1),repeat=2):
            factors = [mul(phase(h[0]*v),phase(h[1]*w)) for v,w in zip(*u)]
            factors.append(powers([(F(0),F(-d,2)) if j else (F(1,2),F(0))
                                   for j,d in zip(b,h)]))
            value += sum(weights[k]*prod(a+k*c for a,c in factors) for k in points)
        assert value == true
    print('Two-copy rational interpolation of the full controller passed')


def scheduling():
    for i in range(1,151):
        schedule(F(1,2**i))
    for j in [2,3,4,7,65536,2**35-1]:
        for d in [-1,0,1]:
            schedule(xmax*(j+F(d,2**90))/2)
    print('Rational schedules at short delays and near integer thresholds passed')


if __name__=='__main__':
    assert __debug__
    direct()
    independent_grid()
    discrete_pointer()
    rational_restriction()
    scheduling()
