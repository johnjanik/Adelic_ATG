"""A rational check of the modular preparation versus interval accuracy bound."""
from fractions import Fraction as F
from math import prod, log, pi
from shared import write


def constants(points):
    assert len(set(points))==len(points) and all(0<x<1 for x in points)
    a=1/prod(points)
    b=sum((1-x*x)/x * prod((1-x*y)/abs(x-y) for y in points if y!=x)
          for x in points)
    return a,b


def main():
    points=[F(1,4),F(1,3),F(1,2)]
    a,b=constants(points)
    assert a==24 and b==F(7615,24)
    assert (a-4)/b==F(96,1523)
    print('At domination C=16 the three-sample floor is exactly', (a-4)/b)
    times=[log((1+x)/(1-x))/pi for x in points]
    print('Modular times',*(f'{t:.9f}' for t in times))
    rows=[]
    for n in range(2,17):
        samples=[F(1,4)+F(i,4*(n-1)) for i in range(n)]
        a,b=constants(samples)
        assert a>=2**n
        for root in [1,4,16,64,256]:
            eps=max(F(0),(a-root)/b)
            assert 0<=eps<=1
            rows.append([n,root**2,str(eps),f'{float(eps):.10g}'])
    write('floors','sample_count domination exact_lower_bound decimal_approximation',rows)
    # For an equal-gap controller, the initially lower dark state is a
    # binomial spin state in the energy basis. Domination on that sector
    # requires Z * <0|exp(-omega Jx)|0>.
    q=F(21,20)
    for n in [16,32,64,128,256,512,1024]:
        exact=sum(q**k for k in range(-n//2,n//2+1))*((1+q)**2/(4*q))**(n//2)
        assert exact>=q**(n//2)
        if n==1024:
            print('1024-link dark-sector domination exceeds',10**12)
            assert exact>10**12


if __name__=='__main__':
    main()
