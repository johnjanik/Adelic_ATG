"""Arithmetic rounding of a finite simulator spectrum on a fixed time interval."""
from fractions import Fraction as F
from math import floor,ceil,exp,log,log2,cos,pi
from common import *


def approximate(y,N):
    k=floor(y/log(2))
    r=y-k*log(2)
    m=min(N,max(N//2,round(N*exp(-r))))
    weight=F(N<<k,m)
    assert F(1,2)<=F(m,N)<=1
    assert abs(k*log(2)+log(N/m)-y)<=1/N+1.e-12
    return k,m,weight


def test():
    x=.2
    t=pi/log(2)
    P,Q=arrays(x,partition(codes(5),{0,1}))
    a=np.log(np.linalg.eigvalsh(P))
    b=np.log(np.linalg.eigvalsh(Q))
    omega=a[np.r_[True,np.diff(a)>1.e-10]]-a[0]
    assert len(omega)==8
    out=[]
    for L in (4,8,16,32,64,128,256,512,1024):
        N=L**2
        width=np.ptp(b)+(L+1)*sum(omega)
        K=ceil(width/log(2))
        M=n*(L+2)**(len(omega)-1)
        J=(M-1).bit_length()
        assert 2**J>=M
        # All possible residual labels use a common cylinder of modulus 6N.
        # Also check each edge of the octave partition and sample actual eigenvalues.
        for m in range(N//2,N+1):
            assert (F(m,N)*(6*N))%6==0
        v=[0.,width]
        v.extend(k*log(2) for k in range(K))
        rng=np.random.default_rng(345)
        for _ in range(128):
            levels=rng.integers(L+2,size=len(omega))
            v.append(float(omega@levels+max(b)-rng.choice(b)))
        approximants=[approximate(y,N) for y in v]
        assert all(k<=K for k,m,r in approximants)
        # The largest numerator and denominator of any reduced frequency
        # ratio are at most 2**K * N, even across distinct octave boundaries.
        for j,(_,_,u) in enumerate(approximants):
            z=u/approximants[-1-j][2]
            assert max(z.numerator,z.denominator)<=N<<K
        upper=min(1.,8*(1-cos(pi/(L+1)))+t/N)
        out.append([L,M,N,K,2*J,K+2*J+1,fmt(K+log2(N)),fmt(upper)])
    write('rounding','length dimension N doubling neutral total height_bits_upper distance_upper',out)
    print('Nine rounding sizes, all octave boundaries and common finite cylinders checked.')
    print('The listed normalized errors are upper bounds over a modular half-turn.')
    print('The height column bounds a single rational frequency ratio, excluding the basis change.')


if __name__=='__main__':
    test()
