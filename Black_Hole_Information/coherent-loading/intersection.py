"""An optional common subwindow for the original mark and a reachable rational mark."""
from fractions import Fraction as F
from math import gcd,lcm
from pulse import V, SCALE, primitive, show
from arithmetic import Z,MASS,joint,measure


def check(b):
    print("Denominator",b)
    a=b+1
    q=F(a,b)
    assert gcd(a,2*b)==1 and 4*q*q<5
    base=[(F(1,3),F(1,2)),(F(1,3),F(1,2)),(F(4,5),F(1))]
    moduli=[2*b,2*b,48*a*a]
    # With the open real intervals, the floor of the reciprocal is bounded
    # by ceil(1/lo)-1. A common multiple of 1..floor is sufficient.
    for t in [F(1),F(2),q]:
        for (lo,hi),m,r in zip(base,moduli,[t,t,t**-2]):
            assert 0<lo*r<hi*r<=1
            end=-(1//(-lo*r))-1
            assert 1<=end<=4
            assert m*r%lcm(*range(1,end+1))==0
    # Doubling has no predecessor by x3. For q, exclude y1 divisible by a.
    assert base[2][0]*4>1 and gcd(2*b,a)==1
    assert base[0][1]*q<2*base[0][0]
    # The q-image has y1 divisible by a, and the source does not.
    assert moduli[0]*q%a==0
    num=F(1,6)*(1-1/F(a))/(4*b*b*48*a*a)
    def log(t,j):
        return F(primitive(t,True)[j],SCALE)
    def mass(j):
        return num*log(F(3,2),j)*log(F(5,4),j)/(V[1-j]*Z[1-j]**2)
    lo,hi=mass(0),mass(1)
    print('Common source mass in',*show((lo,hi),36))
    def sci(t):
        return f'{float(t):.10g}'
    rel=(lo/MASS[1])**6,(hi/MASS[0])**6
    print('Conditional six-address fraction in the reference law, approximately',sci(rel[0]),sci(rel[1]))
    assert 0<lo<hi<MASS[0]
    def marked(back,i):
        val=F(1)
        for j,r in enumerate(joint(q)):
            val*=measure(j!=1,[r]+([1/r] if back else []))[i]
        return val
    def marginal(i):
        return (marked(False,i)-marked(True,1-i))/(V[1-i]*Z[1-i]**2)
    ml,mu=marginal(0),marginal(1)
    print('First marked mass in',*show((ml,mu),36))
    assert mu>=ml>hi
    print('All three labels have positive, disjoint ranges on the common source.')


if __name__=='__main__':
    check(20)
    check(10**7)
