"""Rational certificates for a nonzero half-turn transition in each failing orbit."""
from itertools import permutations
from fractions import Fraction as Q
from math import factorial, comb
from core import *
from leading import edges

K=72
s0=Q(7853981633974483,10**16)
tol=Q(1,10**10)
C=np.kron(np.eye(20,dtype=int),np.ones((4,4),dtype=int)-np.eye(4,dtype=int))


def constants():
    def arctan(q):
        # The exact value lies between successive alternating partial sums.
        a=sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(20))
        return a,a+Q(1,41*q**41)
    a,b=arctan(5)
    c,d=arctan(239)
    assert s0-Q(1,10**15)<4*a-d<4*b-c<s0+Q(1,10**15)
    tail=Q(17**(K+1),factorial(K+1))/(1-Q(17,K+2))
    assert tail+336*Q(1,10**15)<tol/10
    assert 0<s0<Q(4,5)


def orbits(r):
    todo=set(groups(r))
    def image(h,p):
        # For a four-bit difference, bit five is the parity of the first four.
        v=h if r==5 else h+((h.bit_count()%2)<<4)
        return sum((v>>b&1)<<j for j,b in enumerate(p[:r]))
    while todo:
        H=min(todo,key=lambda k:(len(k),sorted(k)))
        orbit={frozenset(image(h,p) for h in H) for p in permutations(range(5))}
        assert orbit<=todo
        todo-=orbit
        yield H,orbit


def vector(i):
    z=[0]*n
    z[i]=1
    return z


def products(A):
    adj=[np.flatnonzero(row).tolist() for row in A]
    assert np.all((A==0)|(A==1)) and np.array_equal(A,A.T)
    return lambda v: [sum(v[j] for j in row) for row in adj]


def coefficients(E,d,i,j):
    # Entry (i,j) of the kth superoperator power at I. For d=2 keep
    # the first derivative with respect to E, evaluated at E=0.
    A=products(C+E if d==1 else C)
    B=products(E)
    a,b=vector(i),vector(j)
    if d==1:
        left,right=[a],[b]
        for _ in range(K):
            left.append(A(left[-1]))
            right.append(B(right[-1]))
        return [sum((-1)**u*comb(k,u)*sum(v*w for v,w in zip(left[k-u],right[u]))
                    for u in range(k+1)) for k in range(K+1)]
    # derivative of (C+t E)^k - k t C^(k-1) E at zero
    g=[0]*n
    out=[0]
    for k in range(1,K+1):
        u=B(a)
        g=[v+w for v,w in zip(A(g),u)]
        out.append(g[j]-k*u[j])
        a=A(a)
    return out


def sample(r,H):
    pi=partition(codes(r),H)
    d=edges(r,pi)[0]
    assert d
    E=extend((D==d)&np.equal.outer(pi,pi)).astype(int)*same
    assert max(E.sum(axis=1))<=9
    # Choose a ready input and a port in the other list not present in the input.
    a,b=next((i,j) for i in range(20) for j in range(20)
             if pi[i]==pi[j] and D[i,j]==d and ports[i]!=ports[j])
    c=min(set(ports[b])-set(ports[a]))
    i,j=4*b+ports[b].index(c),4*a
    coeff=coefficients(E,d,i,j)
    z=[Q(0),Q(0)]
    for k,u in enumerate(coeff):
        z[k%2]+=(-1)**(k//2)*u*s0**k/factorial(k)
    lower=max(map(abs,z))-tol
    assert lower>Q(1,10)
    # This comparison at finite x is illustrative. Only the rational bound proves nonvanishing.
    x=.0001
    direct=turn(x,pi)[i,j]*np.exp(1j*np.pi*np.log1p(-x)/np.log1p(4*x/(1-x)))/x**(d-1)
    assert abs(direct-complex(*z))<.001
    return [d,format(words[a],'06b'),format(words[b],'06b'),c,
            *[f'{float(v):.12g}' for v in z],int(lower*10**8)/1.e8]


def run():
    constants()
    rows=[]
    for r in (4,5):
        f=codes(r)
        for H,orbit in orbits(r):
            d=edges(r,partition(f,H))[0]
            assert all(edges(r,partition(f,L))[0]==d for L in orbit)
            if d:
                rows.append([r,name(r,H),len(orbit),*sample(r,H)])
    write('witness','bits subgroup multiplicity distance from_word to_word port real imag abs_lower',rows)
    assert len(rows)==38 and sum(z[2] for z in rows)==438
    for d in (1,2):
        g=[a for a in rows if a[3]==d]
        print('Distance',d,'orbits',len(g),'groups',sum(a[2] for a in g),
              'least certified component',min(a[-1] for a in g))
    print('All 38 rational Taylor checks passed, including the remainder and argument bounds.')


if __name__=='__main__':
    run()
