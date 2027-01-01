"""Check the finite reserve, exact multiplicities and the declared angle range."""
from fractions import Fraction as Rat
from math import comb, lcm, log, log10, pi
import numpy as np

import experiment as ex


def masses():
    # Z tail: 1/L_n <= (n+1)/2**n and log(1+1/n) <= 1/n.
    z = 0.
    level = 1
    for n in range(1, 65):
        level = lcm(n, level)
        z += log(1+1/n)/level
    assert .9685 < z < .9686
    p_low, p_double, p_match = ex.supply()
    assert p_double > .22 and p_low.min() > .003
    print(f"Z {z:.12f}, doubling {p_double:.10f}, minimum small ratio {p_low.min():.10f}")
    lower = Rat(comb(6,2)*2**4,3**6)
    for j in range(1, ex.J):
        band = 0
        for k in range(6*j+1):
            if 3*j <= 2*k < 5*j:
                assert comb(6*j,k) <= comb(6*j,k+j)
                band += comb(6*j,k)*2**(6*j-k)
        prob = Rat(band,3**(6*j))
        assert prob >= (lower if j < 8 else 1-Rat(16,3*j))
        for b in range(ex.B):
            r = Rat(17+2*b,16)
            q = 2**j*r
            source = prob*r/(1+r)
            both = source*(1+1/q)
            assert Rat(16,100) < source < both <= 1
            assert abs(float(both)-p_match[j*ex.B+b]) < 1.e-14
    print(f"First octave band mass {lower}, minimum joint match {p_match.min():.10f}")
    # Uniform envelope for the entire parameter box, with constructive interference.
    k = ex.K
    amp = np.sqrt(2*pi)*(1.25*1.18*np.exp(-.5*(1.04*k)**2) +
                         .90*1.35*np.exp(-.5*(1.19*k)**2))
    bound = max(amp*ex.GAIN/np.sqrt(ex.POL))
    assert bound < .587 < .68 and .75*np.tan(.68)+2**(-ex.BITS) < np.sqrt(1-.75**2)
    print(f"Maximum angle envelope {bound:.8f} rad")


def reserve():
    n = ex.SHOTS
    # Mean minima and targets in units of N. The doubling line is per j >= 1.
    pairs = [(6400*Rat(3,1000),16),(480*Rat(22,100),96),
             (16*Rat(16,100),2),(2*Rat(9,16),1)]
    exponents = [(mu-target)**2/(2*mu) for mu,target in pairs]
    assert min(exponents) == Rat(1,144)
    settings = 2*ex.J*ex.B
    budget = 2*ex.B*n*sum(6400+80*6*j for j in range(ex.J))
    assert budget == 2234725171200
    log_failure = log10(4*settings) - n*float(min(exponents))/log(10)
    print("Chernoff exponents in units of N:", *(str(f) for f in exponents))
    print(f"Raw record cap {budget:,}, accepted shots {settings*n:,}")
    print(f"Log10 upper bound for any supply failure per pulse {log_failure:.5f}")
    assert log_failure < -780


if __name__ == "__main__":
    masses()
    reserve()
