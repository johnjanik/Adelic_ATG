"""Outward bounds on the phase-cycled arithmetic edge. Python standard library."""
from pathlib import Path
from math import prod, factorial
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'finite-delay'))
from certificate import (pulse, LEVELS, PRIMES, leakage, ZERO, D, bounds, ln,
                         F, V, Z, add, neg, mul, div, conj, times, total,
                         sine_over_t, lower, upper, write, tag)
from arithmetic import LCM


def signal_terms(s):
    # Q=B1 is the fourth position on the distinguished block.
    # The coherence of interest is 2 Re[U_30 R_03 conjugate(U_33)].
    w=pulse(s)
    r=total(times(times(x,conj(y)),(bounds(d),ZERO))
            for x,y,d in zip(w[0],w[3],LEVELS))
    terms=[]
    for i,x in enumerate(LEVELS):
        for j,y in enumerate(LEVELS):
            if i==j: continue
            a=times(w[3][i],conj(w[0][i]))
            b=times(w[3][j],conj(w[3][j]))
            z=times(times(a,b),r)
            terms.append((x/y,z))
    return terms


def eval_rate(terms,t):
    # (exp(it log r)-1)/t including its continuous zero-delay limit.
    # The subtracted constant sums to zero by unitarity.
    from functools import lru_cache
    @lru_cache(None)
    def factor(r):
        h=max(r,1/r)
        k=sine_over_t(h,abs(t)/2)
        a=neg(mul(bounds(t/2),mul(k,k)))
        b=sine_over_t(h,abs(t))
        return a,b if r>1 else neg(b)
    re=total(times(z,factor(r)) for r,z in terms)[0]
    return tuple(F(2*v,D) for v in re)


def proof():
    # Keep the full original high tag. Only the inverse boxes are rounded
    # outwards. The top may have several partners outside the four positions.
    qlo=tag()
    t=F(9,5)
    v=prod(1-F(1,p) for p in PRIMES)*prod(1-F(1,p*p) for p in PRIMES)
    qhi=v*ln(F(234,231),1)*F(25,256)*ln(F(72,71),1)/(4*(18*10)**2*t*V[0]*Z[0]**2)
    assert qlo<qhi
    for a,b,c,d,f in [(128,130,231,234,t),(128,143,231,256,t),(230,234,71,72,1/t**2)]:
        assert a<=c/f<d/f<=b
    assert 130*LEVELS[2]<231 and F(231,1)/t*LEVELS[1]>130
    assert PRIMES==[2,3,5,7,11,13,17,19,23]
    eta2=leakage()
    guard=F(106,100)*F(76,100)/2*(6*1002)**2*eta2/2
    # A new prime is necessary in every off-block edge. Average over
    # unrestricted Haar factors on the tagged address before summing cells.
    average=guard/29**2
    print('Maximum pointwise correction',upper(guard,14))
    print('Maximum mean correction',upper(average,14))
    mesh=F(8,10)*F(6,10)/2*((6*F(8,1000))**2/(8*4**2)
                               +F(6,10)**2/(3*8*32**2))
    print('Bilinear error',upper(mesh,12))
    rows=[]
    lo,hi=F(1),F(-1)
    for i in range(17):
        s=998+F(i,4)
        terms=signal_terms(s)
        for j in range(-16,17):
            a,b=eval_rate(terms,F(j,32))
            lo,hi=min(lo,a),max(hi,b)
            rows.append([int(4*s),j,lower(a,15),upper(b,15)])
    print('Core minimum and maximum',lower(lo,13),upper(hi,13))
    assert lo-mesh-guard>F(2,1000)
    a=(lo-mesh-average)*qlo
    b=(hi+mesh+average)*qhi
    print('Unconditional oriented rate',lower(a,21),upper(b,21))
    assert F(546,10**16)<a<b<F(602,10**16)
    write('edge','four_s thirtytwo_t lower upper',rows)


def visibility():
    # Mean of squared transition leakage into and out of the local B1.
    # Q fixes x1 above 231/256. The other state arm is unrestricted.
    M=F(256,231)
    m=prod(1-F(1,p) for p in PRIMES)*ln(F(234,231),1)/(18*Z[0])
    acc=F(0)
    for j in range(1,56):
        acc+=(ln(M*M*(j+1),1)**3-ln(M*M*j,0)**3)/(12*LCM[j])
    # log^2(M sqrt(u)) <= u on u>=56. L_j >= 2^(j-1).
    acc+=F(4,2**56)
    bound=m*M*acc/(2*Z[0])
    print('B1 input probability below',upper(m,12))
    print('Loss coefficient below',upper(bound,13))
    assert bound<F(12,10**6)


if __name__=='__main__':
    assert __debug__
    proof()
    visibility()
