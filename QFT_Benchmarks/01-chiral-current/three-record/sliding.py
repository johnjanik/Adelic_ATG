"""Exact transition counts for overlapping triples on a stationary binary line."""
from itertools import product
from math import log, fsum
import numpy as np
from signclock import save

states = list(product((0, 1), (-1, 1), (-1, 1)))
A = np.zeros((8, 8), dtype=np.int64)
for i, (a, x, y) in enumerate(states):
    for b in (0, 1):
        t = -1 if (a, b) == (0, 1) else 1
        A[i, states.index((b, y, t*x*y))] += 1
assert all(A.sum(axis=0) == 2)
assert all(A.sum(axis=1) == 2)
assert (np.linalg.matrix_power(A, 6) == 8).all()

if __name__ == '__main__':
    save('transition', 'a x y '+' '.join(f'next{i}' for i in range(8)),
         [[*v, *A[i]] for i, v in enumerate(states)])
    x = np.array([s[1] for s in states])
    for lag in range(1, 7):
        assert x@np.linalg.matrix_power(A, lag)@x == 0
    for sign in (1, -1):
        for u, v, w in product([-1, 1], repeat=3):
            count = sum(A[i, j] for i, (_, xx, yy) in enumerate(states)
                        for j, (_, _, zz) in enumerate(states)
                        if (xx*sign, yy*sign, zz*sign) == (u, v, w))
            assert count == 2+sign*u*v*w
    print('8 uniform states, exact independence after 6 transitions, both triple signs checked')
    # At m=1/2 the adjacent T signs have masses 1/2,1/4,1/4,0.
    cond = 1.5*log(2) + .75*log(.75)+.25*log(.25)
    r = (1/3)**3
    lower = log(2)-cond-log(1-r*r)/6
    # Renewal distances between 01 patterns equal independent geometric runs summed.
    cost = fsum((l-1)*2.**(-l)*log(l-1) for l in range(2, 120))/4
    print('fair-sign divergence per site, universal lower, achieved, upper gap')
    print(lower, cost, cost-lower)
    assert 0 < cost-lower < .00730
    # Independent check of the five-T Markov witness.
    p = [.75, .25]
    k = [[2/3, 1/3], [1., 0.]]
    expect = 0.
    for seq in product([0, 1], repeat=5):
        value = p[seq[0]]*(-1)**(seq[0]+seq[1]+seq[3]+seq[4])
        for i, j in zip(seq, seq[1:]):
            value *= k[i][j]
        expect += value
    assert abs(expect-r) < 1e-15
