"""Exact and numerical checks of the independent-filter and uncut-reference tests."""
from fractions import Fraction as F
from math import log,pi,lcm
from register import *


def product():
    # Ready input has a single upper port. The target heavy row has three upper
    # partners. Every other target differs from it at just one site.
    v=np.ones((4,4),dtype=int)*2
    v[1:,:]=-1
    for i in range(1,4):
        v[i,i]=3
    assert np.array_equal(v[1:]@v[1:].T,16*np.eye(3,dtype=int)-4*np.ones((3,3),int))
    assert np.array_equal(v[1:]@v[0],np.zeros(3))
    eig=np.linalg.eigvalsh(v.T@v)
    assert np.allclose(eig,[4,16,16,16])
    # Realize this scaled matrix by product filters before the single projection.
    map0=np.array([[1,1],[0,0]])
    maps=[map0]+[np.array([[-1,3],[2,2]])]*3
    U=maps[0]
    for M in maps[1:]:
        U=np.kron(M,U)
    K=U[np.ix_([14,12,10,6],[1,2,4,8])]
    assert np.array_equal(K,4*v)
    print('A product filter attains condition number 2 and relative probability defect 3/5.')
    rng=np.random.default_rng(2503)
    for _ in range(1000):
        c=rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))
        Y=c[:,0,None]*np.ones((4,4))
        Y[1:]+=np.diag(c[:,1])[1:]
        singular=np.linalg.svd(Y,compute_uv=False)
        assert singular[0]>=2*singular[-1]-1.e-13
    print('1000 complex filters with a common heavy row passed the obstruction check.')


def moment():
    # The root z has 2**z=-3. Bound the remaining terms by rational inequalities.
    assert 3**5<2**8 and F(1,3)**2<F(2,3)**5
    # For n>=4 sum (n+1) 2^-n = 3/4.
    residual=F(2,3)*(F(3,2)+F(1,6)+F(3,4))
    assert F(7,4)-residual==F(5,36)
    z=(log(3)+1j*pi)/log(2)
    assert abs(2**z+3)<1.e-13
    L=1
    V=0
    integral=0j
    partial=-1+0j
    for j in range(1,81):
        previous=L
        L=lcm(L,j)
        V+=1/(j*(j+1)*L)
        integral+=((j+1)**(z-1)-j**(z-1))/((z-1)*L)
        if j>1:
            partial+=j**(z-1)*(1/previous-1/L)
    assert abs((z-1)*integral-partial)<1.e-13
    assert abs(partial)>7/4-float(residual)
    print('Unnormalized numerator modulus lower bound 5/36.')
    print('Absolute window moment (density 1/lambda):',fmt(abs(integral/V)))


def alternative():
    # Symmetric rational reflection with unit vector (1,2,2,2)/sqrt(13).
    v=np.array([1,2,2,2])
    L=13*I-2*np.outer(v,v)
    assert np.array_equal(L@L,169*I)
    assert np.array_equal(L[0],[11,-4,-4,-4])
    assert 121+3*16==169
    drop=F(88,169)**2
    print('Alternative loaded half-turn, hit probability per partner',drop)


if __name__=='__main__':
    product()
    moment()
    alternative()
