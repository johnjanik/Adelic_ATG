"""Exact auxiliary inclusion tests in the X eigenbasis."""
from itertools import product
import sympy as sp
from blocks import words, ports, codes, space, write


def run(r):
    f=codes(r)
    x=sp.symbols('x',real=True)
    p=(1+x)/2
    q=(1-x)/2
    # Expected sign, and the centered covariance for each available matrix factor.
    mu=[sp.Rational(sum((-1)**(a>>j&1) for a in f),20) for j in range(r)]
    assert set(mu)==({sp.Rational(-1,5)} if r==4 else {0})
    for j in range(r):
        cov=sum(((-1)**(a>>j&1))*(((-1)**(a>>j&1))*x-mu[j]*x)
                for a in f)/20
        assert sp.expand(cov-(1-mu[j]**2)*x)==0

    # Of the single-site algebras invariant for the initial pair state,
    # I sees scalars, X sees the exchange, and M sees the full matrix algebra.
    stat=[]
    for pattern in product('IXM',repeat=r):
        allowed=sum(1<<j for j,v in enumerate(pattern) if v=='M')
        works=all(ports[i]==ports[k] or
                  ((a^b)&~allowed)!=0 for i,a in enumerate(f) for k,b in enumerate(f))
        assert works==('M' not in pattern)
        stat.append([r,''.join(pattern),2**pattern.count('X')*4**pattern.count('M'),
                     int(works),int('I' not in pattern)])
    assert sum(row[3] for row in stat)==2**r
    assert sum(row[3]*row[4] for row in stat)==1
    print(r,'bits:',3**r,'product algebras,',2**r,'with persistent bare inclusions.')

    # A classical algebra rotated inside one degenerate eigenspace of b.
    # The unit vector v=(|1>+|2>)/sqrt(2) yields a rational projection.
    e=sp.eye(1<<r)
    v=e[:,1]+e[:,2]
    P=v*v.T/2
    weight=lambda s:p**(r-s.bit_count())*q**s.bit_count()
    def Z(h):
        return e[:,[s^h for s in space(r)]]
    assert P*P==P and weight(1)==weight(2)
    # In the generated binary algebra the row indexed by zero is diagonal.
    assert all(P[0,h]==0 and Z(h)[0,h]==1 for h in space(r) if h)
    i,j=next((i,j) for i,a in enumerate(f) for j,b in enumerate(f)
             if a^b==3 and ports[i]!=ports[j] and (words[i]^words[j]).bit_count()==2)
    assert (words[i]^words[j]).bit_count()==2
    a,b=f[i],f[j]
    value=(weight(1^a)+weight(2^a))/2
    assert value.subs(x,sp.Rational(1,5))>0
    assert sp.simplify(sp.trace(P*Z(a)*sp.diag(*map(weight,space(r)))*Z(b))-value)==0
    print('A degenerate spectral plane preserves the bare inclusion but leaks a list coherence.')
    return stat


if __name__=='__main__':
    write('sites','bits sites dimension persistent every_site_visible',run(4)+run(5))
