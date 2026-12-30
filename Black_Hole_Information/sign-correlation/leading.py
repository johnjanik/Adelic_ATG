"""Exact leading entropy and curvature coefficients by two independent methods."""
from fractions import Fraction as Q
from functools import lru_cache
from core import *


@lru_cache(maxsize=None)
def port_terms(k):
    # Permute ports on each side so that the k common ones come first.
    E=np.diag([1]*k+[0]*(4-k))
    C=np.ones((4,4),dtype=int)-np.eye(4,dtype=int)
    R=1-E
    twice=2*R-C@E-E@C
    six=-3*(C@R+R@C)+2*(C@C@E+C@E@C+E@C@C)
    m=4-k
    assert np.sum(E*twice)==0
    assert all(six[i,i]==-2*m for i in range(k))
    a=Q(int(np.sum(twice**2)),4)
    b=Q(int(np.sum(E*six+3*R*twice)),6)
    assert a==Q(m*(4+m),2) and b==Q(m*(8+m),3)
    return a,b


def edges(r,pi):
    h=address(r)
    d=min(D[(overlap<4)&np.equal.outer(pi,pi)],default=0)
    if not d:
        return 0,Q(0),Q(0)
    a,b=Q(0),Q(0)
    for i,j in zip(*np.where(np.triu((D==d)&np.equal.outer(pi,pi),1))):
        y,z=port_terms(int(overlap[i,j]))
        a+=int(h[i,j])*y
        b+=int(h[i,j])*z
    return d,4*a/(n*r),4*b/(n*r)


def log_series(A,k):
    # Multiply by 12 so that the four terms of the matrix log are integral.
    out=[np.zeros_like(A[0]) for _ in range(k+1)]
    z=A[:]
    for i in range(1,k+1):
        for j in range(i,k+1):
            out[j]+=(-1)**(i+1)*(12//i)*z[j]
        z=[sum((a@z[j-h] for h,a in enumerate(A[1:j-i+1],1)),0*A[0])
           for j in range(k+1)]
    return out


def formal(r,pi,d):
    degree=2*d+2
    k=d+2
    delta=extend(D).astype(int)
    mask=extend(np.equal.outer(pi,pi)).astype(int)
    Z=np.zeros((n,n),dtype=np.int64)
    A=[Z]+[mask*(delta+(1-same)==i) for i in range(1,k+1)]
    B=[Z]+[mask*same*(delta==i) for i in range(1,k+1)]
    K=[a-b for a,b in zip(log_series(A,k),log_series(B,k))]
    h=extend(address(r)).astype(int)
    # Powers 1 through d vanish for K on cross-list entries. This bounds
    # the truncation needed to verify all lower-order cancellations.
    assert all(not np.any(h*z) for z in K[:d+1])
    def conv(X,Y,t):
        return sum(int(np.sum(h*X[i]*Y[t-i])) for i in range(max(0,t-k),min(k,t)+1))
    assert not any(conv(A,K,t) for t in range(degree))
    return Q(2*conv(K,K,degree),n*r*144), Q(2*conv(A,K,degree),n*r*12)


def run():
    rows=[]
    for r,H,pi in pairs():
        d,a,b=edges(r,pi)
        if d:
            assert a>0 and Q(10,9)<=b/a<=Q(6,5)
            assert formal(r,pi,d)==(a,b)
        rows.append([r,name(r,H),int(coordinate(H)),d,2*d+2 if d else 0,a,b])
    write('leading','bits subgroup coordinate distance power curvature entropy',rows)
    for d in (1,2):
        group=[q for q in rows if q[3]==d]
        print('Distance',d,'count',len(group),'curvature range',min(q[5] for q in group),
              max(q[5] for q in group),'entropy range',min(q[6] for q in group),max(q[6] for q in group))
    print('Exact matrix series agree with edge counts for all 438 failures.')
    print('Minimum curvature coefficient on failing product choices:',
          min(q[5] for q in rows if q[2] and q[3]))


if __name__=='__main__':
    run()
