"""Equal flag and memory gaps. Check the complete physical Hamiltonian and all inputs."""
from shared import *
from scipy.linalg import expm
from sweep import model, vec, potential


def get_path(N,c,b):
    links,zones=model(N)
    v=potential(zones,c,b)+c*((zones>0)&(zones<4))
    assert np.array_equal(v,c+b*(zones==2))
    return links,zones,v


def check_matrix():
    N=16
    links,zones=model(N)
    S,W,_=gates(-.782)
    edges=[np.eye(16),S,W,W,S]
    labels=[np.eye(16),S,W@S,S,np.eye(16)]
    Q=kron(np.eye(8),np.diag([0.,1.]))
    M=kron(np.eye(4),np.diag([0.,0.,1.,1.]))
    assert np.linalg.norm(S@(M+Q)-(M+Q)@S)<1e-13
    K=kron(np.eye(N+1),Q+M).astype(complex)
    for j,a in enumerate(links,1):
        E=edges[zones[j]] if zones[j]!=zones[j-1] else np.eye(16)
        k=16*j
        K[k:k+16,k-16:k]=a*E
        K[k-16:k,k:k+16]=a*E.conj().T
    cols=np.array([4*j+c for j in range(4) for c in range(2)])
    init=np.eye(16)[:,cols]
    for theta in [.12,np.pi/3,1.78,np.pi]:
        physical=expm(1j*theta*K)[:,cols]
        expected=np.zeros_like(physical)
        for b in (0,1):
            path=vec(links,potential(zones,0,b),[theta])[0]
            seed=init@kron([dark,bright][b],np.diag([1,np.exp(1j*theta)]))
            expected+=np.vstack([amp*labels[z]@seed for amp,z in zip(path,zones)])
        assert np.linalg.norm(physical-expected,ord=2)<1e-12
    print('Charged memory and flag conserve their total energy at both swaps.')
    print('Full 272-dimensional propagation agrees with the two-sector reduction.')


def compare():
    rows=[]
    for N in [16,32,64,128,256,512,1024]:
        result={}
        dest=np.eye(1,N+1,N)[0]*(1j**(N%4))
        for b in (0,1):
            for c in (0,1):
                links,zones,v=get_path(N,c,b)
                y=vec(links,v,[np.pi])[0]
                result[c,b]=np.linalg.norm(y-dest*((-1)**c)*(1j**b))
            assert abs(result[0,b]-result[1,b])<1e-11
            if b==0:
                assert max(result[0,b],result[1,b])<1e-11
        rows.append([N,fmt(result[0,1]),fmt(2*np.sqrt(8*np.pi/N))])
    write('matched','links endpoint_vector_error duhamel_bound',rows)
    assert result[1,1]<.002868
    print('The worst endpoint is exactly the uncharged lower bright sector.')
    print('The 1024-link norm estimate is',fmt(result[0,1]))


if __name__=='__main__':
    check_matrix()
    compare()
