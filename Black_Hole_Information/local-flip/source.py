"""Arithmetic tests for a direct 21/20 flip. No pulse-strength fit is used."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'direction'))
from arithmetic import V, Z, SCALE, primitive, show, coupling, joint, measure

if not __debug__:
    raise SystemExit('Enable assertions.')

q=F(21,20)
# Enclose pi via the alternating series in Machin's identity.
def atan_inv(n):
    t=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(30))
    return t,t+F(1,61*n**61)

x,y=atan_inv(5),atan_inv(239)
PI=(16*x[0]-4*y[1],16*x[1]-4*y[0])

def ln(r,i):
    return F(primitive(F(r),True)[i],SCALE)

def triple(moves,i):
    return prod(measure(j!=1,[joint(r)[j] for r in moves])[i] for j in range(3))

def reference(i):
    return V[1-i]*Z[1-i]**2

def first(i):
    return (triple([q],i)-triple([q,1/q],1-i))/reference(i)

def rect(i):
    # Lower corner u1,u2 between 1/2 and 1/q with max >5/7, u3>9/16.
    return (ln(2/q,i)*(1/q-F(1,2))-ln(F(10,7),1-i)*F(3,14))*ln(F(16,9),i)/reference(i)

def isolated(i):
    return rect(i)*(6/PI[1-i]**2)**2/(20*21)**2

def chain(i):
    # Three consecutive levels and no predecessor, by excluding 21 | y1.
    return (ln(2/q**2,i)*(1/q**2-F(1,2))*ln(2/q**4,i)
            *(1-1/F(21))/(20*21)**4/reference(i))

def finite(N):
    # Condition the two residual Haar tests at all primes through N.
    ps=[p for p in range(2,N+1) if all(p%d for d in range(2,int(p**.5)+1))]
    prob=prod(1-1/F(p*p) for p in ps)
    return 1-(6/PI[1]**2/prob)**2

def main():
    permitted=sorted(set(F(a,b) for a in range(1,22) if 21%a==0
                         for b in range(1,21) if 20%b==0 and F(3,4)<F(a,b)<F(7,5)))
    assert permitted==[1,q] and F(9,16)/q**2>F(1,2)
    assert q**4<2 and 21%2 and 20%3
    # On the rectangle, a common divisor 7 is absent on the lower level,
    # but is always present on the upper one. The conditional lower
    # probability of the first finite arm being a 7-adic unit is 7/8.
    assert 20%7!=0 and 21%7==0
    assert F(sum(i!=0 for i in range(7) for j in range(7) if i or j),48)==F(7,8)
    print('Single-arm sign subset has fraction 7/8 in the explicit rectangle.')
    print('Only allowed ratios on the isolated rectangle',*(str(s) for s in permitted))
    lam=coupling(q)
    print('Pulse coefficient',*show(lam))
    print('Flip strength',*show((PI[0]/2/lam[1],PI[1]/2/lam[0]),9))
    print('Modular quarter-turn',*show((PI[0]/2/ln(q,1),PI[1]/2/ln(q,0)),10))
    for label,fn in [('Full first source',first),('Isolated rectangle',isolated),('Three-level witness',chain)]:
        lo,hi=fn(0),fn(1)
        assert 0<lo<=hi
        print(label,*show((lo,hi),21))
    assert isolated(1)<first(0)
    print('Certified isolated fraction above',show((isolated(0)/first(1),)*2,11)[0])
    print('Mean attempts for rectangle',float(1/isolated(0)))
    for n in [7,31,101,1009]:
        fail=finite(n)
        assert 0<fail<2/F(n)
        print('Prime cutoff',n,'exceptional fraction below',show((fail,fail),10)[1])

if __name__=='__main__':
    main()
