"""Check the intrinsic eight-dimensional real clock and the G2 frequency defect."""
import numpy as np
import sympy as sp
from frame import L, I, write


def rates(x, p=1):
    F = [sum(sp.binomial(m, j)**2*x**j for j in range(m+1)) for m in range(4)]
    ratios = [sp.cancel(F[m]/((1-x)*F[m-1])) for m in (1, 2, 3)]
    t = [sp.cancel((w-1)/(w+1)) for w in ratios]
    return [sp.cancel((1+p*s)/(1-p*s)) for s in t]


def main():
    x = sp.Symbol('x')
    a, b, c = rates(x)
    f2 = 1+4*x+x**2
    f3 = 1+9*x+9*x**2+x**3
    d = sp.cancel(a*b/c)
    assert sp.cancel(d-f2**2/((1-x)*f3)) == 0
    assert sp.expand(f2**2-(1-x)*f3-2*x**2*(9+8*x+x**2)) == 0
    assert sp.series(sp.log(d), x, 0, 3).removeO() == 18*x**2
    p = sp.Symbol('p')
    h, k, l = rates(x, p)
    assert sp.series(sp.cancel(h*k/l), x, 0, 3).removeO().expand() == 1+18*p*x**2

    def defect(T):
        return (T@L-L@T-np.einsum('ji,jkl->ikl', T, L)).flatten()
    E = [np.outer(I[j+1], I[j])-np.outer(I[j], I[j+1]) for j in (2, 4, 6)]
    H = np.stack([defect(T) for T in E], axis=1)
    assert np.array_equal(H[:, 0], H[:, 1]) and np.array_equal(H[:, 0], H[:, 2])
    assert H.any()
    print('Rotation derivations on the three marked planes require signed sum zero.')
    print('Strict gap numerator', sp.factor(f2**2-(1-x)*f3))
    rows = []
    for y in map(sp.Rational, ['0.00000001', '.00001', '.001', '.01', '.1', '.2', '.5', '.8']):
        for t in [sp.Rational(1, 2), sp.Rational(3, 4), sp.Integer(1)]:
            A, B, C = [v.subs({p:t, x:y}) for v in (h, k, l)]
            assert A*B > C > B > A > 1
            freq = [sp.log(w).evalf(45) for w in (A, B, C)]
            delta = sp.log(A*B/C).evalf(45)
            corrected = [v+sign*delta/3 for v, sign in zip(freq, [-1, -1, 1])]
            assert abs(corrected[0]+corrected[1]-corrected[2]) < 1.e-40
            rows.append([f'{float(v):.12g}' for v in (y, t, *freq, delta, delta/3, delta/(3*freq[2]))])
    write('defect', 'x p omega1 omega2 omega3 excess optimal_shift relative_distance', rows)
    print('Clock defect and optimal frequency shifts verified at', len(rows), 'parameter pairs.')


if __name__ == '__main__':
    main()
