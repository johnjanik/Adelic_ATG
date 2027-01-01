"""One biased bit pays for two parallel conditional exchanges of arithmetic records."""
from itertools import product
from math import log, sin, pi
import numpy as np
from signclock import a, f, weights, row
from stream import binary, cost
from crossings import save

# L, U, and the complement. Entries are 12 times the antisymmetric kernel.
kernel = np.array([[0, 12, 12], [-12, 0, -10], [-12, 10, 0]])
beta = 1-a
assert np.array_equal(kernel, -kernel.T)
assert np.max(abs(kernel@weights/12-beta*f)) < 1e-15
signs = (1, -1)


def transform(z, x, y, seed):
    threshold = (12+kernel[x, y])//2
    label = z if seed < threshold else -z
    return (label, x, y, seed) if label == 1 else (label, y, x, seed)


def arm(z, t):
    # The time path is the restriction of a controlled transposition in
    # the swap crossed product. Each single-W term has zero expectation.
    p = np.zeros(3)
    for x, y, seed in product(range(3), range(3), range(12)):
        _, chosen, _, _ = transform(z, x, y, seed)
        w = weights[x]*weights[y]/12
        p[x] += w*(1-sin(t)**2)
        p[chosen] += w*sin(t)**2
    target = weights*(1+z*beta*f*sin(t)**2)
    assert max(abs(p-target)) < 2e-15
    return p


def output(bias, tx, ty):
    out = np.zeros((2, 3, 3))
    for i, flag in enumerate(signs):
        for b, z2 in product(signs, repeat=2):
            z1 = b*flag*z2
            out[i] += (1+b*bias)/8*np.outer(arm(z1, tx), arm(z2, ty))
    base = np.einsum('i,j,k->ijk', [.5, .5], weights, weights)
    d = bias*beta**2*(sin(tx)*sin(ty))**2
    assert np.max(abs(out/base-1-d*np.einsum('i,j,k->ijk', signs, f, f))) < 4e-14
    for i in range(3):
        assert np.max(abs(out.sum(axis=i)-base.sum(axis=i))) < 2e-15
    price = (cost(d)+cost(-d))/2
    assert abs(np.sum(out*np.log(out/base))-price) < 4e-15
    assert price <= binary(bias)+1e-15
    return d, price, row(1000, d)[2]


if __name__ == '__main__':
    states = set(product(signs, range(3), range(3), range(12)))
    assert {transform(*p) for p in states} == states
    for z, x, y, s in states:
        label, u, v, seed = transform(z, x, y, s)
        assert sorted([x, y]) == sorted([u, v]) and seed == s
    print('reversible branch states', len(states), 'optimal coefficient', beta)
    bias = .5/beta**2
    print('neutral bit bias, input cost (nats), output delta, output cost, gain')
    for b in [-bias, 0, bias]:
        print(b, binary(b), *output(b, pi/2, pi/2))
    for b, x, y in product([-.8, -.5, .5, .8], np.linspace(0, pi/2, 8), np.linspace(0, pi/2, 8)):
        output(b, x, y)
    print('256 unequal and equal time tests of all proper marginals passed')
    save('path', 'angle delta output_nats gain',
         [[t, *output(bias, t, t)] for t in np.linspace(0, pi/2, 101)])
