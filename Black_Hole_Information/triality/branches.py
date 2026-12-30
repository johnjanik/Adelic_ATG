"""Check the modular inclusions, leaks and stability of the first accepted pair."""
from itertools import permutations, product, combinations
import numpy as np
from statistic import matrices
from frame import write


def close(a, b):
    global largest
    err = np.max(abs(a-b))
    largest = max(largest, err)
    assert err < 3.e-11, err


largest = 0.


def twirl(r):
    words, D, W, Z, _ = matrices(r)
    n = len(words)
    D, W, Z = (np.asarray(m, dtype=int) for m in (D, W, Z))
    # Count ordered-pair orbits under permutations fixing the pivot.
    def orbits(flip):
        unseen = {(a, b) for a in range(n) for b in range(n)}
        maps = []
        for perm in permutations(range(1, 2*r)):
            f = (0,)+perm
            maps.append([words.index({f[k] for k in S}) for S in words])
        if flip:
            maps += [[n-1-k for k in M] for M in maps]
        count = 0
        while unseen:
            count += 1
            a, b = next(iter(unseen))
            orb = {(M[a], M[b]) for M in maps}
            unseen -= orb
            assert len({(D[i, j], Z[i, i]*Z[j, j]) for i, j in orb}) == 1
        return count
    assert (orbits(False), orbits(True)) == (4*r, 2*r)
    # Local products of independent phase noise map the full pulsed family to itself.
    for z in (1., .9, .5):
        R = (.2**D)/n
        C = np.ones((n, n))
        for j in range(2*r):
            signs = np.array([1 if j in w else -1 for w in words])
            C *= (1+z)/2+(1-z)/2*np.outer(signs, signs)
        close(R*C, ((.2*z*z)**D)/n)
        close((Z@R@Z)*C, Z@(R*C)@Z)
    return D, W, Z


def block(R, n):
    Q = R.reshape(2, n, 2, n)
    A = np.trace(Q, axis1=1, axis2=3)
    B = np.trace(Q, axis1=0, axis2=2)
    return A, B, np.linalg.norm(R-np.kron(A, B), 'nuc')


def basis(r):
    words = [set(w) for w in combinations(range(2*r-2), r-1)]
    n = len(words)
    D = np.array([[len(v-w) for w in words] for v in words])
    d = np.tile(D, (2, 2))+np.kron(1-np.eye(2, dtype=int), np.ones_like(D))
    return n, D, d


def examples(r, q, x):
    n, D, d = basis(r)
    z = np.repeat([1, -1], n)
    S = x**d/(2*n)
    eq = ((d == 0) | (d == r)).astype(int)
    ones = np.ones_like(S)
    for name in ('ideal', 'pivot', 'equality', 'all_equality'):
        c = {'ideal': ones, 'pivot': (1+np.outer(z, z))/2,
             'equality': eq, 'all_equality': eq}[name]
        hit = eq if name == 'all_equality' else ones
        gram = (1-q)*hit/(1-q*c)
        state = S*gram
        A, B, gap = block(state, n)
        close(np.trace(state), 1.)
        close(gap, block(state*np.outer(z, z), n)[2])
        strength = 2*A[0, 1]/x
        if name in ('ideal', 'pivot'):
            close(gap, 0.)
            close(strength, 1 if name == 'ideal' else 1-q)
            close(B, x**D/n)
        else:
            close(np.diag(gram[:, ::-1]), 1.)
            assert gap >= x**r*(1-abs(strength))-1.e-13
            if name == 'all_equality':
                close(gap, x**r)
            if name == 'equality':
                t = 1-q
                close(strength, t)
                assert gap >= x*x*t*(1-t)-1.e-13
                if r == 3:
                    F = np.eye(n)[:, ::-1]
                    J = (D == 1).astype(int)
                    close(gap, np.linalg.norm(t*(1-t)*x*x*J+(1-t*t)*x**3*F, 'nuc')/n)
        yield [r, q, x, name, *[f'{v:.10g}' for v in (strength, gap, gap/x**2, gap/x**r)]]


def random_controls(r):
    rng = np.random.default_rng(937+r)
    n, D, d = basis(r)
    for _ in range(50):
        q = rng.uniform(.01, .94)
        x = rng.uniform(.02, .9)
        def gram():
            V = rng.normal(size=(n, 4))+1j*rng.normal(size=(n, 4))
            V /= np.linalg.norm(V, axis=1)[:, None]
            V = np.vstack([V, V[::-1]])
            return V@V.conj().T
        C = gram()
        delta = 1-np.diag(C[:n, n:]).real.mean()
        for clean in [False, True]:
            T = np.ones_like(C) if clean else gram()
            G = (1-q)*T/(1-q*C)
            R = G*x**d/(2*n)
            A, B, gap = block(R, n)
            a = 2*A[0, 1].real/x
            assert gap+1.e-13 >= x**r*(1-abs(a))
            assert 1-abs(a)+1.e-13 >= q*delta/(1+q)
            if clean:
                assert gap+1.e-13 >= x*x*(1-q)/(1+q)*(1-abs(a))
                if r == 3:
                    U = (D == 1).astype(float)/4
                    F = np.array([[0, 1], [1, 0]])
                    close(np.trace(R@np.kron(F, U)), x*np.trace(B@U))


if __name__ == '__main__':
    rows = []
    for r in range(1, 4):
        twirl(r)
        if r > 1:
            random_controls(r)
            for q, x in product((.25, .5, .8), (.001, .01, .2, .8)):
                rows += list(examples(r, q, x))
    write('branches', 'r silence_probability x apparatus pair_ratio product_error error_over_x2 error_over_xr', rows)
    print('Pivot orbits and both expectation symmetries verified for r=1,2,3.')
    print(len(rows), 'branch comparisons and 200 complex Gram tests passed.')
    print(f'Largest residual {largest:.3e}.')
