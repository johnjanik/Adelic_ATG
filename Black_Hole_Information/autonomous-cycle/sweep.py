"""Static nearest-neighbor clock. The only physical phase drive is the flag energy."""
from shared import *
from scipy.linalg import eigh_tridiagonal, expm

cuts=np.pi*np.array([1,2,6,7])/8
p=np.sin(cuts/2)**2


def model(N):
    k=np.arange(1,N+1)
    links=np.sqrt(k*(N+1-k))/2
    sites=np.arange(N+1)
    zones=np.searchsorted(p,sites/N,side='right')
    assert np.array_equal(np.unique(zones),np.arange(5))
    assert np.array_equal(4-zones,zones[::-1])
    return links,zones


def potential(zones,c,b):
    return np.array([c,0,b,0,c],float)[zones]


def vec(links,v,angles):
    eig,u=eigh_tridiagonal(v,links)
    return (np.exp(1j*np.outer(angles,eig))*u[0])@u.T


def analytic(N,theta):
    # Exact ideal bare path vector, up to the common spin phase convention.
    from scipy.special import gammaln
    j=np.arange(N+1)
    amp=(gammaln(N+1)-gammaln(j+1)-gammaln(N+1-j))/2
    amp+=j*np.log(np.sin(theta/2))+(N-j)*np.log(np.cos(theta/2))
    return 1j**(j%4)*np.exp(amp)


def integrated(theta,c,b):
    return c*(min(theta,cuts[0])+max(0,theta-cuts[3]))+b*max(0,min(theta,cuts[2])-cuts[1])


def physical():
    # Check the reduction independently on a full physical Hamiltonian.
    N=16
    links,zones=model(N)
    S,W,_=gates(.91)
    edges=[np.eye(16),S,W,W,S]
    labels=[np.eye(16),S,W@S,S,np.eye(16)]
    Q=kron(np.eye(8),np.diag([0.,1.]))
    K=kron(np.eye(N+1),Q).astype(complex)
    for j,a in enumerate(links,1):
        U=edges[zones[j]] if zones[j]!=zones[j-1] else np.eye(16)
        k=16*j
        K[k:k+16,k-16:k]=a*U
        K[k-16:k,k:k+16]=a*U.conj().T
    cols=np.array([4*j+c for j in range(4) for c in range(2)])
    init=np.eye(16)[:,cols]
    for theta in [.27,np.pi/2,2.1,np.pi]:
        run=expm(1j*theta*K)[:,cols]
        expected=np.zeros_like(run)
        for c in (0,1):
            for b in (0,1):
                v=potential(zones,c,b)
                path=vec(links,v,[theta])[0]
                term=init@kron([dark,bright][b],np.diag([1-c,c]))
                expected+=np.vstack([amp*labels[z]@term for amp,z in zip(path,zones)])
        assert np.linalg.norm(run-expected,ord=2)<1e-12
    print('Direct 272-dimensional array agrees with the four scalar Jacobi chains.')


def one(N):
    links,zones=model(N)
    # Midpoint of the loaded interval and the end of the forward sweep.
    times=np.array([np.pi/2,np.pi])
    path=analytic(N,times[0])
    dest=np.eye(1,N+1,N)[0]*(1j**(N%4))
    final=mid=lost=0.
    for c in (0,1):
        for b in (0,1):
            v=potential(zones,c,b)
            x,y=vec(links,v,times)
            blank=np.exp(1j*integrated(times[1],c,b))*dest
            final=max(final,np.linalg.norm(y-blank))
            # At a given site the dressed vector is an orthogonal flag/memory
            # configuration unless its two bit values equal the ideal ones.
            levels=[(0,c),(c,0),(c,b),(c,0),(0,c)]
            good=np.array([levels[z]==levels[2] for z in zones])
            ref=path*np.exp(1j*integrated(times[0],c,b))
            col=np.sqrt(np.linalg.norm((x-ref)[good])**2+
                         np.linalg.norm(x[~good])**2+np.linalg.norm(ref[~good])**2)
            mid=max(mid,col)
            lost=max(lost,1-abs(y[-1])**2)
            if not c and not b:
                assert np.linalg.norm(y-dest)<1e-10
    bound=4*np.sqrt(8*np.pi/N)
    assert final<bound and mid<bound+4*np.exp(-N*(np.pi/4)**2/8)
    return [N,*map(fmt,[final,mid,lost,bound])]


def main():
    physical()
    rows=[one(N) for N in [16,32,64,128,256,512,1024]]
    write('sweep','links endpoint_vector_error midpoint_basis_error finish_loss duhamel_bound',rows)
    for line in rows:
        print('N',line[0],'endpoint',line[1],'midpoint probe',line[2])
    N=128
    links,zones=model(N)
    t=np.linspace(0,np.pi,161)
    x=vec(links,potential(zones,0,1),t)
    probs=abs(x)**2
    assert np.max(abs(probs.sum(axis=1)-1))<1e-12
    rows=[[fmt(u/np.pi)]+[fmt(row[zones==z].sum()) for z in range(5)] for u,row in zip(t,probs)]
    write('profile','time_over_pi entry prepared loaded unloaded restored',rows)

if __name__=='__main__':
    main()
