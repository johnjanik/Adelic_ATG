"""Finite-strength certificate from the leakage control of Phase memory, pp. 16-18."""
from math import factorial
from pulse import F, ln, source, coupling, plus, minus, scale, show, report, over, ONE


def h(x):
    return plus(scale(-x, ln(x)), scale(x-1, ln(1-x)))


def trig(z, parity):
    # Last retained power is negative. For z in (0,1) this is a lower bound.
    assert 0 < z < 1
    return sum((-1)**k*z**(2*k+parity)/factorial(2*k+parity) for k in range(6))


if __name__ == '__main__':
    s = 140
    r = F(3, 2)
    lo, hi = scale(s, coupling(r))
    m = F(706, 1000)
    assert min(trig(lo, 1), trig(hi, 0)) > m
    p = source(r, True)
    # Earlier outward upper bounds on integrated squared leakage and energy coefficient.
    leak = F('0.00000002883909773')
    W = F('0.0000000437746087')*s**2
    factor = p[0]-s*s*leak/m
    ideal = scale(r+1, minus(h((1+(r-1)*m*m)/(1+r)), h(1/(1+r))))
    C = factor*ideal[0]
    assert F('.00027483') < C < W
    cost = h(F(2, 3))
    print('140 certified C lower, W upper', show((C, W), 14))
    print('140 infimal rate bracket', show(over(cost, (C, W)), 6))
    assert 741 < cost[0]/W and cost[1]/C < 2317
    # A cruder all-strength bound on two-copy success at the calibration.
    two = source(F(2), True)[1]
    acceptance = (F('3.37')*two)**2/2
    d = minus(ln(F(2)), h(F(41, 81)))
    print('doubling success upper', show((0, acceptance), 17)[1])
    report('doubling accepted bits', over(d, ln(F(2))), 16)
    print('raw per site lower (accepted signs only)', int(2*cost[0]/(acceptance*d[1])))
    assert 2*cost[0]/(acceptance*d[1]) > 30800000000
