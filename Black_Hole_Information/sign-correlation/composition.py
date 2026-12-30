"""Test ordinary composition of the relative clocks, including common phases."""
from core import *
from motion import power


def residual(U,V):
    a=np.vdot(V,U)
    return np.linalg.norm(U-(a/abs(a) if a else 1)*V)/np.sqrt(len(V))


def run():
    x=.2
    records=[]
    for r,H,pi in pairs():
        T,L=arrays(x,pi)
        a=matrix_log(T)
        b=matrix_log(L)
        edge=np.linalg.norm(T@L-L@T)
        defect=np.linalg.norm(a@b-b@a)
        ok=good(pi)
        assert ok==(edge<1.e-11)==(defect<1.e-11)
        U=turn(x,pi)
        W=turn(x,pi,phase=np.pi/2)
        gap=residual(U,W@W)
        assert ok==(gap<1.e-11)
        # The cocycle law still holds, with the reference modular twist.
        B=power(L,np.pi/(2*np.log1p(4*x/(1-x))))
        assert np.linalg.norm(U-W@B@W@B.conj().T)<2.e-11
        records.append([r,name(r,H),*[f'{u:.11g}' for u in (edge,defect,gap)]])
    write('composition','bits subgroup commutator_scaled log_commutator composition',records)
    failures=[float(row[-1]) for row in records if float(row[-1])>1.e-11]
    assert len(failures)==438
    print('At x=1/5 all 441 relative clocks satisfy the twisted law.')
    print('The three preserving choices compose as ordinary time evolutions.')
    print('Normalized composition defect over 438 failures:',min(failures),'to',max(failures))
    T,L=arrays(x,[0]*20)
    G,_=arrays(x,list(range(20)))
    squared=np.sum(x**(2*D+2)*2*overlap*(4-overlap))
    assert squared>0 and abs(np.linalg.norm(G@L-L@G)**2-squared)<1.e-12
    assert np.linalg.norm(G@T-T@G-(1-x)*(G@L-L@G))<1.e-12
    for A in (T,L):
        logG=matrix_log(G)
        assert np.linalg.norm(logG@A-A@logG-np.log1p(4*x/(1-x))*(G@A-A@G)/(4*x))<1.e-12
    print('The four-port clock fails to preserve both unrestricted data and pointer densities.')


if __name__=='__main__':
    run()
