"""Bounds on one full three-arm pulse, without selecting a rare rectangle."""
from fractions import Fraction as F
from pathlib import Path
from math import gcd, lcm, factorial, isqrt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'resonant-trigger'))
from resources import V, Z, q, r, u, v, w, mass as known_mass, coupling, ln, PI, upper, lower, write
from arithmetic import measure, over, DEPTH, LCM, SCALE, rounded, integral

if not __debug__:
    raise SystemExit('Enable Python assertions.')


c, d = F(6,5), F(4,3)
e, y = F(8,7), F(7,5)
assert v/w == v*c/d == c/e == y/(v*e) == q and w*c == d and v*c == y


def mass(z):
    if z not in [c,d,e,y]:
        return known_mass(z)
    a,b=z.numerator,z.denominator
    moves={F(i,j) for i in range(1,a+1) if a%i==0 for j in range(1,b+1)
           if b%j==0 and F(i,j)**2>F(4,5) and F(i,j)<F(5,3)}
    assert moves=={1,z}
    assert F(3,5)<1/z and F(4,5)/z**2>F(1,3)
    assert (F(4,5)/z**2<F(1,2))==(z in (d,y))
    return tuple(ln(F(5,3)/z,i)*(1/z-F(3,5))*ln(F(5,4),i)
                 *(6/PI[1-i]**2)**2/(V[1-i]*Z[1-i]**2)/(a*b)**2
                 /(3 if z in (d,y) else 1) for i in (0,1))


def ceil_unit(x):
    return -(-x.numerator*SCALE//x.denominator)


def root_upper(x):
    return F(isqrt(x.numerator*SCALE**2//x.denominator)+1, SCALE)


def square_weight(z):
    """Upper raw integral of 1/x^2 over the source of the z arrow."""
    if z<1:
        # The action preserves dx dy. The reciprocal source is the range.
        return z*z*square_weight(1/z)
    lo, hi = z, DEPTH
    if lo >= hi:
        return F(4,2**DEPTH)
    knots = sorted({lo,hi} | {t*j for t in (1,z) for j in range(1,DEPTH)
                                if lo<t*j<hi})
    val = 0
    for a,b in zip(knots, knots[1:]):
        d = LCM[int(a/z)]
        index = lcm(LCM[int(a)], z.denominator * (d//gcd(z.numerator,d)))
        val += ceil_unit(F(b-a)/index)
    return F(val,SCALE) + F(4,2**DEPTH)


def state_mass(z):
    """Raw probability of the entire triple source, not the isolated cell."""
    first = over(measure(True,[z]), Z)
    middle = over(measure(False,[z]), V)
    third = over(measure(True,[z*z]), Z)
    return rounded(tuple(first[j]*middle[j]*third[j]/z**2 for j in [0,1]))


def totals(N=48):
    # A,B are half of the squared trace L2 commutator norms with log h,h.
    # R bounds variance from all edges other than r, L bounds ||[log h,G]||.
    A = B = R = L = 0
    for a in range(2,N+1):
        for b in range(1,a):
            if gcd(a,b)>1:
                continue
            z = F(a,b)
            lam = coupling(z)[1]
            A += ceil_unit(lam**3*ln(z,1)**2)
            # h=(V/Z)^2/(x1*x3), the middle source has raw length V*tau(P).
            h2 = V[1]/Z[0]**4*square_weight(z)*measure(False,[z])[1]*square_weight(1/z**2)
            B += ceil_unit(lam**2*(z-1)**2*h2)
            L += ceil_unit(2*lam*ln(z,1))
            if z!=r:
                R += ceil_unit(lam**2*(1+z)*state_mass(z)[1])
        integral.cache_clear()
    V0 = V[0]
    second = V[1]**2*square_weight(F(1))**2/Z[0]**4
    logN = ln(N,1)
    # Decreasing tails from the numerator cutoff.
    A = F(A,SCALE)+(logN**2+logN/5+F(1,50))/(10*N**10*V0**9)
    B = F(B,SCALE)+second/(6*N**6*V0**6)
    R = F(R,SCALE)+F(2,7*N**7)/V0**7
    L = F(L,SCALE)+(logN+F(1,2))/(N**2*V0**3)
    print('Height cutoff',N)
    for label,x in zip(['A','B','Other variance','Derivative norm','Trace h^2'],
                       [A,B,R,L,second]):
        print(label,'at most',upper(x,17))
    p = state_mass(r)
    extra = (1+1/r)*R+(1+r)*coupling(r)[1]**2*state_mass(r*r)[1]
    C = (V0/Z[1])**2
    W = root_upper(A*B)
    # Uniform alternative from -log(x1*x3) in the initial state.
    log2 = sum((ln(F(j+1,j),1)*(ln(j,1)+ln(j+1,1)))/LCM[j]
               for j in range(1,DEPTH))
    log2 += F(2*DEPTH+4,2**(DEPTH-2))
    cap = log2/Z[0]
    assert W < F(1,10000000)
    print('Dominant source mass',lower(p[0],15),upper(p[1],15))
    print('Mean external squared coupling at most',upper(extra,17))
    print('Upper full cost coefficient',upper(W,16),'absolute cap',upper(cap))
    # Relative to Q=log(h)/log(q), with the minimum of h as lower bound.
    fisher = 4*L**2*second/(C*ln(q,0)**2)
    print('Upper full Fisher coefficient',upper(fisher,10))
    return W,cap,extra,p,fisher


def lower_sin(x,k=7):
    assert 0 <= x <= PI[0]/2 and k%2==1
    return sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(k+1))


def bounds(s, info):
    W,cap,extra,p,fisher = info
    lo = F(0)
    if s*coupling(r)[1] < PI[0]/2:
        d = lower_sin(s*coupling(r)[0])
        # Project the exact evolution onto the two endpoints of each r edge.
        S = p[0]*d*d - s**2*min(1,s*coupling(r)[1])*extra
        lo = max(lo,(r-1)*ln(r,0)*S)
    # Valid also at large s throughout the stated calibration interval.
    for z in [q,v,w]:
        x = s*coupling(z)[0]
        assert s*coupling(z)[1] < PI[0]/2
        lo = max(lo,mass(z)[0]*(z-1)*ln(z,0)*lower_sin(x)**2)
    hi = min(W*s*s,cap)
    assert 0 < lo <= hi
    return lo,hi,s*s*fisher


if __name__ == '__main__':
    info = totals()
    rows = []
    for s in [1,6,30,70,140,210,270,1000,3290]:
        a,b,c = bounds(s,info)
        rows.append([s,lower(a,18),upper(b,18),upper(c,10)])
        print('Strength, full cost bounds and Fisher upper',*rows[-1])
    write('energy','s cost_lo cost_hi fisher_hi',rows)
