"""Interval certificate on the four strongly coupled positions.

Every address passing the finite local predicates can have additional
positions. They are accounted for by a uniform squared leakage estimate.
All signs in this file use integer and Fraction arithmetic.
"""
from math import prod, factorial, gcd, ceil
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'modular-current'))
from circulation import (F,V,Z,D,ZERO,bounds,neg,add,mul,div,ln,coupling,
                         upper,lower,write)
from arithmetic import integral

assert __debug__
LEVELS=[F(1),F(6,5),F(3,2),F(9,5)]
PRIMES=[2,3,5,7,11,13,17,19,23]
N=96
STEPS=88
TAIL=F(1,10**28)
ONE=bounds(1)
ZERO_C=(ZERO,ZERO)


def conj(a):
    return a[0],neg(a[1])


def plus(a,b):
    return add(a[0],b[0]),add(a[1],b[1])


def times(a,b):
    x,y=a
    z,w=b
    return add(mul(x,z),neg(mul(y,w))),add(mul(x,w),mul(y,z))


def total(terms):
    out=ZERO_C
    for term in terms:
        out=plus(out,term)
    return out


def pulse(s):
    g=[[bounds(*(s*u for u in coupling(max(a/b,b/a)))) if a!=b else ZERO
        for b in LEVELS] for a in LEVELS]
    assert max(sum(x[1] for x in row) for row in g)<s*D*8//1000
    assert F(9**(STEPS+1),factorial(STEPS+1))<TAIL
    I=range(4)
    power=[[ONE if i==j else ZERO for j in I] for i in I]
    X=[[ (power[i][j],ZERO) for j in I] for i in I]
    for m in range(1,STEPS+1):
        def entry(i,j):
            y=ZERO
            for k in I:
                y=add(y,mul(g[i][k],power[k][j]))
            return div(y,m)
        power=[[entry(i,j) for j in I] for i in I]
        for i in I:
            for j in I:
                val=power[i][j]
                if m%4>=2: val=neg(val)
                X[i][j]=plus(X[i][j],(ZERO,val) if m%2 else (val,ZERO))
    small=bounds(-TAIL,TAIL)
    return [[plus(z,(small,small)) for z in row] for row in X]


def sine_over_t(r,t):
    # Alternating Taylor series with |t log r|<0.3. Continuous at t=0.
    x=bounds(ln(r,0),ln(r,1))
    assert x[1]<D*6//10 and 0<=t<=F(1,2)
    value=term=x
    y=neg(mul(mul(x,x),bounds(t*t)))
    for j in range(1,12):
        term=div(mul(term,y),2*j*(2*j+1))
        value=add(value,term)
    assert F(3,10)**24/factorial(25)<TAIL
    return add(value,bounds(-TAIL,TAIL))


def core(s,t):
    W=pulse(s)
    b=ZERO
    for w,r in zip(W[0],LEVELS):
        b=add(b,mul(times(w,conj(w))[0],bounds(r)))
    out=ZERO
    # K=W* P W and T=W* Q W have rank one on this block.
    # M_ij=(d_i+d_j-2b) K_ij is the removed coherence in the D basis.
    for i,x in enumerate(LEVELS):
        for j,y in enumerate(LEVELS[:i]):
            K=times(conj(W[0][i]),W[0][j])
            T=times(conj(W[3][j]),W[3][i])
            M=add(bounds(x+y),neg(add(b,b)))
            z=mul(times(K,T)[1],mul(M,sine_over_t(x/y,t)))
            out=add(out,add(z,z))
    return tuple(F(z,D) for z in out)


def smooth(n):
    for p in PRIMES:
        while n%p==0: n//=p
    return n==1


def leakage():
    # Squared Hilbert-Schmidt norm of the off-block rectangle. Round each
    # squared edge up to prevent Fraction denominator growth.
    q=10**30
    mass=0
    for a in range(2,N+1):
        for b in range(1,a):
            if gcd(a,b)>1 or 47*a>=100*b or smooth(a*b): continue
            mass+=-(-q*coupling(F(a,b))[1]**2//1)
        integral.cache_clear()
    assert 1/V[0]**3<5
    return 8*(F(mass,q)+F(25,6*N**6))


def address():
    # Half-open dyadic labels, ignoring null boundaries.
    x=[(F(a,256),F(b,256)) for a,b in [(128,130),(128,142),(231,233)]]
    assert x[2][0]>F(9,10) and x[0][1]<x[1][1]<F(5,9)
    possible=sorted({F(a,b) for a in range(1,19) if 18%a==0
                     for b in range(1,11) if 10%b==0 and F(9,10)<F(a,b)**2<4})
    assert possible==LEVELS
    for r in LEVELS:
        assert all((3*(18/r)**2)%j==0 for j in range(1,int(r*r*F(10,9))+1))
    # The first baseline test occurs once in this block, the last alone
    # passes either the local x1 test or any dyadic high test from 8 bits.
    h_min=(V[0]/Z[1])**2/(x[0][1]*x[2][1])
    h_max=(V[1]/Z[0])**2/(x[0][0]*x[2][0])
    assert F(5,6)<h_min<=h_max<1
    assert x[0][0]*LEVELS[1]>x[0][1]
    assert x[0][1]*LEVELS[2]<F(7,8)<x[0][0]*LEVELS[3]
    assert ceil(130*LEVELS[3])*ceil(233/LEVELS[3]**2)*F(3,2*256**2)<(V[0]/Z[1])**2

    assert F(47,50)**2<x[2][0] and ln(F(100,47),1)<F(76,100)
    # Exact valuations on Y1, divisibility on Y2, squarefree residual on Y3.
    M=prod(PRIMES)
    digits=prod(1-F(1,p) for p in PRIMES)*prod(1-F(1,p*p) for p in PRIMES)
    digits/=4*(18*10)**2
    def prob(i):
        return (digits*ln(x[0][1]/x[0][0],i)*(x[1][1]-x[1][0])
                *ln(x[2][1]/x[2][0],i)/(V[1-i]*Z[1-i]**2))
    print('Low flag moduli',10*M,10,(18*M)**2)
    print('Digit ceilings',*((j-1).bit_length() for j in (10*M,10,(18*M)**2)))
    print('Low flag source mass',lower(prob(0),20),upper(prob(1),20))
    return prob(0)


def tag():
    # Tag the final high endpoint. Pull its three dyadic windows back by 9/5.
    t=LEVELS[-1]
    x1=(F(231,256)/t,F(234,256)/t)
    x2=(F(231,256)/t,F(256,256)/t)
    x3=(F(71,256)*t*t,F(72,256)*t*t)
    assert F(1,2)<x1[0]<x1[1]<x2[1]==1/t and x2[0]==x1[0]
    assert F(47,50)**2<x3[0]<x3[1]<1
    cand={F(a,b) for a in range(1,19) for b in range(1,11)
          if 18%a==0 and 10%b==0 and F(47,50)<F(a,b)<2}
    assert cand==set(LEVELS)
    for r in LEVELS:
        assert all((3*(18/r)**2)%j==0 for j in range(1,int(r*r/x3[0])+1))
    c0,c1=(V[0]/Z[1])**2,(V[1]/Z[0])**2
    assert c1<x1[0]*x3[0]
    for r in LEVELS[1:]:
        assert ceil(256*x1[1]*r)*ceil(256*x3[1]/r**2)<c0*256**2
    assert 234*72*F(3,2)<c0*256**2
    assert x1[1]<F(9,16)<x1[0]*LEVELS[1]
    M=prod(PRIMES)
    moduli=18*M,18,(10*M)**2
    # At 9/5 the exact valuations on arm one are those of 18, arm two
    # is divisible by 18, and the third residual after dividing by 10^2
    # is squarefree through 23 and contains a single factor of 3.
    digits=prod(1-F(1,p) for p in PRIMES)*prod(1-F(1,p*p) for p in PRIMES)
    digits/=4*(18*10)**2
    def mass(i):
        # Minimum-source units. In top units the state mass is t times this.
        return (digits*ln(x1[1]/x1[0],i)*(x2[1]-x2[0])
                *ln(x3[1]/x3[0],i)/(V[1-i]*Z[1-i]**2))
    # Check against the direct Haar integral at the top.
    topdigits=digits*F(10,18)**2*F(18,10)**2
    assert topdigits*F(25,256)==digits*(x2[1]-x2[0])*t
    print('High tag moduli',*moduli)
    print('Digit ceilings',*((j-1).bit_length() for j in moduli))
    print('High tag mass in base units',lower(mass(0),20),upper(mass(1),20))
    return mass(0)


def verify():
    p=address()
    q=tag()
    eta2=leakage()
    print('Squared coupling to all outside levels below',upper(eta2,18))
    guard=F(106,100)*F(76,100)/2*(6*1002)**2*eta2/2
    print('Full orbit correction below',upper(guard,12))
    rows=[]
    values=[]
    for s in range(998,1003):
        for j in range(5):
            a,b=core(s,F(j,8))
            rows.append([s,j,lower(a,14),upper(b,14)])
            values.append(b)
    write('core','s eighths lower upper',rows)
    # Bilinear interpolation, using suprema on the entire rectangle.
    interp=F(8,10)*F(6,10)/2*((6*F(8,1000))**2/8+F(6,10)**2/(3*8*64))
    print('Largest grid upper',upper(max(values),12))
    print('Interpolation below',upper(interp,12))
    top=max(values)+interp+guard
    print('Per marked source upper',upper(top,12))
    print('Low flag unconditional upper',upper(top*p,22))
    print('High tag unconditional upper',upper(top*q,22))
    assert top<-F(2,1000) and max(top*p,top*q)<-F(2,10**14)


if __name__=='__main__':
    verify()
