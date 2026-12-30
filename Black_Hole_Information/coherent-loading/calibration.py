"""Rational bounds for the frequency, pulse setting, and cost of an available mark."""
from fractions import Fraction as F
from pulse import V, show, primitive, SCALE, bounds
from arithmetic import Z, root_hi

def main():
    T,D,B=F('.056'),F('.0023'),F('.000016')
    lead,top=F('.000169'),F('.000176')
    rem=B/2+D*T**2/6/(1-T/4)
    smooth=B/2+D*T**2/3/(1-3*T/8)
    diag=D*T/2/(1-T/3)
    deriv=D*T/(1-T/2)
    elasticity=2*smooth/(lead-rem)+2*deriv/(1-diag)
    assert rem<F('.000010') and smooth<F('.000011') and elasticity<F('.14')
    print('Upper bound on |s x\'/x - 2|:',show((elasticity,elasticity))[1])
    x0=F('3.44e-8')
    minimum=int((1-x0)/(4*x0))+1
    print('Every reachable positive rational mark in the interval has denominator >=',minimum)
    N=10**7
    q=F(N+1,N)
    x=F(1,4*N+1)
    assert (1+3*x)/(1-x)==q
    # Evaluate the directed envelope at two separate strengths.
    def bracket(s):
        lo,hi=bounds(s,T,D,B,lead,top)
        return s*s*lo,s*s*hi
    left=max(i for i in range(1,1001) if bracket(F(i,1000))[1]<x)
    right=min(i for i in range(1,1001) if bracket(F(i,1000))[0]>x)
    print('Exact target',x,'has a unique setting of each sign with magnitude between',
          F(left,1000),'and',F(right,1000))
    assert left>=852 and right<=993
    # For q and q^2 take both endpoints above real coordinate 1/2.
    assert q*q<2
    lo=(1/q-F(1,2))**2*(1/(q*q)-F(1,2))/(N**4*V[1]**3)
    hi=1/((N+1)**4*V[0]**3)
    print('Mark coupling in',*show((lo,hi),32))
    # Triple source, with y1 in N Zhat but not (N+1) N Zhat.
    lowlog=lambda t:F(primitive(t,True)[0],SCALE)
    source=(1-1/F(N+1))*lowlog(2/q)*(1/q-F(1,2))*lowlog(2/(q*q))
    source/=N**2*(N+1)**2*V[1]*Z[1]**2
    print('First source arithmetic mass at least',show((source,source),32)[0])
    assert F('5.7e-29')<lo<hi<F('4.58e-28') and source>F('4.2e-29')
    print('Relative pulse strength bound for a direct isolated pi/2 flip exceeds 3.4e27.')
    assert (F('3.14159')/2)/hi>F('3.4e27')


if __name__=='__main__':
    main()
