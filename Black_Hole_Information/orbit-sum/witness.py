"""Exact signed witnesses on non-isolated loops. Reuses fixed-point intervals."""
from math import factorial, floor
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'modular-current'))
from circulation import (F,D,ZERO,add,neg,div,bounds,mul,c,v,y,ln,coupling,write,
                         V,Z,PI,lower,upper)

DEGREE=128
TOL=F(1,10**22)
assert 20**(DEGREE+1)<TOL*factorial(DEGREE+1)


def integers(A,B):
    return sorted(set(F(a,b) for a in range(1,A+1) if A%a==0
                      for b in range(1,B+1) if B%b==0
                      and F(9,10)<F(a,b)**2 and F(a,b)<2))


def matrices(levels,s):
    n=len(levels)
    G=[[bounds(*(s*w for w in coupling(max(x/y,y/x)))) if x!=y else ZERO
        for y in levels] for x in levels]
    assert max(sum(h for l,h in row) for row in G)<s*D//110

    def conjugate(diagonal):
        # Real and imaginary parts of exp(i ad_sG). Remove scalar one
        # from the density in advance. Only off-diagonal entries are needed.
        mat=[[d if i==j else ZERO for i in range(n)] for j,d in enumerate(diagonal)]
        re=[row[:] for row in mat]
        im=[[ZERO]*n for i in range(n)]
        for k in range(1,DEGREE+1):
            def entry(i,j):
                z=ZERO
                for u in range(n):
                    z=add(z,add(mul(G[i][u],mat[u][j]),neg(mul(mat[i][u],G[u][j]))))
                return div(z,k)
            mat=[[entry(i,j) for j in range(n)] for i in range(n)]
            t=re if k%2==0 else im
            for i in range(n):
                for j in range(n):
                    t[i][j]=add(t[i][j],mat[i][j] if k%4<2 else neg(mat[i][j]))
        return [ [[add(x,bounds(-TOL,TOL)) for x in row] for row in t] for t in (re,im)]
    a,b=conjugate([bounds(x-1) for x in levels])
    h,k=conjugate([bounds(ln(x,0),ln(x,1)) for x in levels])
    return [[mul(bounds(2),add(mul(b[i][j],h[i][j]),neg(mul(a[i][j],k[i][j]))))
             for j in range(n)] for i in range(n)]


def check(A,B):
    levels=integers(A,B)
    top=levels[-1]
    # Y3=A^2 times a squarefree integer divisible by 3.
    for r in levels:
        assert (A/r).denominator==1
        assert all((3*(A/r)**2)%j==0 for j in range(1,floor(r*r*F(10,9))+1))
    assert top<2
    # Probability of the minimum source rectangle. Haar squarefree
    # residuals contain 3 with conditional probability 1/4.
    mass=ln(2/top,0)*(1/top-F(1,2))*ln(F(10,9),0)*(6/PI[1]**2)**2
    mass/=4*V[1]*Z[1]**2*(A*B)**2
    n=len(levels)
    edges=[(i,j,1 if x/y0!=y else -1)
           for i,x in enumerate(levels) for j,y0 in enumerate(levels)
           if x/y0 in (c,v,y)]
    if A==105:
        assert edges==[(2,1,1),(3,1,-1),(3,2,1)]
    values=[]
    for s in range(998,1003):
        matrix=matrices(levels,s)
        total=ZERO
        for i,j,sign in edges:
            total=add(total,matrix[i][j] if sign>0 else neg(matrix[i][j]))
        values.append(tuple(F(x,D) for x in total))
    # Each summand has second derivative bounded by (4/110)^2/2.
    err=len(edges)*F(4,110)**2/16
    lo=min(x for x,_ in values)-err
    hi=max(x for _,x in values)+err
    assert hi<0
    print('Levels',*map(str,levels),'number of marks',len(edges))
    print('Source probability above',lower(mass,18),'uniform upper',upper(hi,10))
    return [A,B,' '.join(map(str,levels)),len(edges),lower(mass,18),
            lower(values[2][0],15),upper(values[2][1],15),lower(lo,12),upper(hi,12)]


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    rows=[check(*ab) for ab in [(18,10),(15,8),(105,8)]]
    write('witness','A B order marks source_lower center_lo center_hi uniform_lo uniform_hi',rows)
