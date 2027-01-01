"""Two in-family pulses and a modularly invariant loss of phase information.

Enclose their weighted separation using only rationals. Use the exact
mathematical cut grid. The common factor pi*sinh(1/40) cancels.
"""
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(maxsize=None)
def exp_box(t):
    """Return 2^-80 dyadic bounds for exp(t), for |t| <= 16."""
    assert abs(t) <= 16
    x = t/16
    term = s = Q(1)
    for j in range(1, 33):
        term = term*x/j
        s += term
    err = 3*abs(term*x/33)  # Taylor's theorem, e^|x| < 3.
    assert s > err
    scale = 2**80
    lo = (s-err)**16
    hi = (s+err)**16
    return Q((lo*scale)//1,scale), Q(1+(hi*scale)//1,scale)


def sample(i,shift):
    # h_i E_i/(pi*sinh(delta)) = exp(-t_i) [d f(exp t_i)/dt]^2
    t = Q(i,40)
    lo = hi = 0
    for a,center,width in [(1,Q(-7,20),Q(11,10)),(Q(-3,4),Q(23,20),Q(5,4))]:
        z = (t-center-shift)/width
        coeff = -z*a/width
        bounds = [coeff*r for r in exp_box(-z*z/2)]
        lo += min(bounds)
        hi += max(bounds)
    e0,e1 = exp_box(-t)
    return e0*max(lo,-hi,0)**2, e1*max(abs(lo),abs(hi))**2


def main():
    num_lo = num_hi = den_lo = den_hi = 0
    for i in range(-199,200):
        a,b = sample(i,0)
        c,d = sample(i,Q(2,5))
        num_lo += max(a-d,c-b,0)
        num_hi += max(b-c,d-a)
        den_lo += a+c
        den_hi += b+d
    assert den_lo > 0
    lo,hi = num_lo/den_hi,num_hi/den_lo
    assert Q(34689711,10**8) < lo <= hi < Q(34689712,10**8)
    print("Weighted L1 distance / sum of sampled energies in (0.34689711, 0.34689712)")
    print("No prediction can be within 5% of both targets.")


if __name__ == '__main__':
    main()
