"""Exact interval certificate for the oriented three-position modular current."""
from fractions import Fraction as F
from math import factorial, comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase-memory'))
from energy import c,v,y,ln,PI,V,Z,coupling,lower,upper,write

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

D=10**44
N=64
END=3290
TAIL=F(1,10**22)
ZERO=(0,0)


def bounds(a,b=None):
    b=a if b is None else b
    return int(a*D//1),int(-(-b*D//1))


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def neg(x):
    return -x[1],-x[0]


def mul(a,b):
    z=[i*j for i in a for j in b]
    return min(z)//D,-(-max(z)//D)


def div(a,n):
    return a[0]//n,-(-a[1]//n)


def convolution(a,b):
    w=[ZERO]*(len(a)+len(b)-1)
    for j,p in enumerate(a):
        for k,q in enumerate(b):
            w[j+k]=add(w[j+k],mul(p,q))
    return w


def series():
    # t=s/3290. Remove the identity from the diagonal before expanding.
    levels=[F(1),c,y]
    H=[[bounds(*(END*r for r in coupling(max(a/b,b/a)))) if a!=b else ZERO
        for b in levels] for a in levels]
    assert max(sum(x[1] for x in row) for row in H)*2<6*D
    M=[[bounds(a-1) if a==b else ZERO for b in levels] for a in levels]
    entries=[[],[],[]]
    for n in range(1,N+1):
        def term(i,j):
            z=ZERO
            for k in range(3):
                z=add(z,add(mul(H[i][k],M[k][j]),neg(mul(M[i][k],H[k][j]))))
            return div(z,n)
        M=[[term(i,j) for j in range(3)] for i in range(3)]
        for i in range(3):
            entries[i].append(M[i][(i+1)%3])
    # Omitted power coefficients of a single factor, including the n weight.
    remainder=F((N+1)*6**(N+1),factorial(N+1))/(1-F(6,N+1))
    # sum n*6^n/n! = 6 exp(6) < 3000. A union bound on three factors
    # dominates both the product and its derivative in u=t^2.
    assert 9*remainder*3000**2<TAIL
    coeff=convolution(convolution(entries[0],entries[1]),entries[2])
    return [neg(z) if j%2==0 else z for j,z in enumerate(coeff[::2])]


def bernstein(p):
    n=len(p)-1
    return [sum(F(p[j][1]*comb(k,j),D*comb(n,j)) for j in range(k+1))
            for k in range(n+1)]


def at(p,s):
    t=F(s,END)
    coeff=ZERO
    for z in reversed(p):
        coeff=add(z,mul(coeff,bounds(t*t)))
    return F(coeff[0],D)-TAIL,F(coeff[1],D)+TAIL


def orbit(m):
    # Same real rectangle. In the v-first order require an even
    # squarefree residual on the third arm. This has probability 1/3.
    A,B=(42,5) if m==c else (7,30)
    cand={F(i,j) for i in range(1,A+1) if A%i==0
          for j in range(1,B+1) if B%j==0
          and F(4,5)<F(i,j)**2 and F(i,j)<F(5,3)}
    assert cand=={1,m,y}
    assert F(4,5)/m**2>F(1,2) and F(4,5)/y**2>F(1,3)
    assert int(A/y)%2==0 or m==v
    return tuple(ln(F(25,21),i)*(F(5,7)-F(3,5))*ln(F(5,4),i)*(6/PI[1-i]**2)**2
                 /(A*B)**2/(V[1-i]*Z[1-i]**2)/(3 if m==v else 1) for i in (0,1))


def ratio(m):
    # J_(1 <- 0) per conditional orbit is this factor times I_c(s).
    vand=(c-1)*(y-c)*(y-1)
    return tuple(2*((y-1)*ln(m,i)-(m-1)*ln(y,1-i))/(vand*(1+m+y)) for i in (0,1))


def main():
    p=series()
    dp=[(k*a,k*b) for k,(a,b) in enumerate(p[1:],1)]
    top=max(bernstein(dp))+TAIL
    print('Max upper Bernstein coefficient of P derivative including tail',upper(top,13))
    assert top<0
    print('P(0) bounds',lower(at(p,0)[0],16),upper(at(p,0)[1],16))
    P=at(p,2960)
    assert P[0]>F('0.00001458')
    print('P((2960/3290)^2) above',lower(P[0],17))
    # Isolate the sole change of sign on the full strength bracket.
    left,right=F('2970.88806'),F('2970.88807')
    assert at(p,left)[0]>0 and at(p,right)[1]<0
    print('One positive zero between 2970.88806 and 2970.88807')
    rows=[]
    for m in [c,v]:
        k=ratio(m)
        weight=orbit(m)
        prob=tuple(p0*(1+m+y) for p0 in weight)
        print('Order, conditional multiplier, orbit probability bounds',m,
              lower(k[0],13),upper(k[1],13),lower(prob[0],18),upper(prob[1],18))
        assert prob[0]>0 and k[0]>0
        for s in [6,140,500,1000,1500,2000,2500,2900,2960,2970,2971,3290]:
            g=at(p,s)
            raw=[h*f*F(s,END)**3 for h in g for f in k]
            full=[r*w for r in raw for w in prob]
            rows.append([m,s,lower(min(raw),21),upper(max(raw),21),
                         lower(min(full),29),upper(max(full),29)])
            if s==140:
                print('Benchmark lower and upper',*rows[-1])
        print('Conditional current throughout (6,2960) above',
              lower(k[0]*P[0]*F(6,END)**3,22))
    write('certified','middle s conditional_lo conditional_hi weighted_lo weighted_hi',rows)
    write('bernstein','index derivative_upper',[[i,upper(z+TAIL,14)] for i,z in enumerate(bernstein(dp))])


if __name__=='__main__':
    main()
