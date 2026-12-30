"""Check distinguishability on the physical pulse and the active processor."""
from math import atanh
from core import *
from record import weights


def perfect():
    # Perfect matching between opposite pivot orientations at a fixed port.
    A=[i for i,a in enumerate(words) if a&1]
    B=[i for i,a in enumerate(words) if not a&1]
    def match(k,taken):
        if k==len(A):
            return []
        for j in B:
            if j not in taken and D[A[k],j]==1:
                z=match(k+1,taken|{j})
                if z is not None:
                    return [(A[k],j)]+z
    pairs=[(4*i,4*j) for i,j in match(0,set())]
    for i in A:
        for site in ports[i][1:]:
            j=words.index(words[i]^1^(1<<site))
            pairs.append((4*i+ports[i].index(site),4*j+ports[j].index(site)))
    assert sorted(y for q in pairs for y in q)==list(range(n))
    assert all(i%4==0 or same[i,j] for i,j in pairs)
    assert all(D[i//4,j//4]==1 and same[i,j] for i,j in pairs)
    print('Forty pivot-exchange pairs cover the entire data and pointer corner.')
    return pairs


def raw():
    pairs=perfect()
    rows=[]
    s=np.repeat(all_signs[0],4)
    for x in (.01,.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9):
        T,L=arrays(x,[0]*20)
        assert all(abs(T[i,j]-x)<1.e-14 for i,j in pairs)
        T0,_=arrays(x,codes(4))
        def loss(T):
            return float(np.sum((1-np.outer(s,s))*T*matrix_log(T))/n)
        full=loss(T)
        port=loss(L)
        floor=2*x*atanh(x)
        cap=2*x**3*atanh(x**3)
        assert full>port>=floor>cap>0
        assert abs(loss(T0)-cap)<2.e-13
        rows.append([x,*[f'{u:.11g}' for u in [full,port,floor,cap,cap/full]]])
    write('pivot','x full pinched floor active_cap retained_fraction',rows)
    print('Twelve pulsed and restricted pivot costs checked against the bounds.')


def blocks(r,name):
    # Each tuple (basis, scalar) represents either a full matrix block or
    # the scalar algebra on a subspace. Sum the density in a scalar block.
    d=2**r
    Z=np.eye(d,dtype=complex)
    if name=='trace':
        return [(Z,True)]
    if name=='plane':
        a,b=Z[:,1].copy(),Z[:,2].copy()
        Z[:,1]=(a+1j*b)/np.sqrt(2)
        Z[:,2]=(a-1j*b)/np.sqrt(2)
        return [(Z[:,:2],False),(Z[:,2:],True)]
    if name=='pair':
        return [(Z[:,[0,d-1]],False),(Z[:,1:d-1],True)]
    if name=='rotated':
        a,b=Z[:,1].copy(),Z[:,2].copy()
        Z[:,1]=(a+b)/np.sqrt(2)
        Z[:,2]=(a-b)/np.sqrt(2)
        return [(Z[:,1:2],True),(Z[:,[0]+list(range(2,d))],True)]
    raise ValueError(name)


def test(r,x,name):
    f=codes(r)
    p=weights(r,x)
    tot=gap=energy=pivot=off=0.
    for V,scalar in blocks(r,name):
        d=1 if scalar else V.shape[1]
        Y=np.stack([V[np.arange(len(p))^a,:] for a in f])
        R=np.einsum('asj,s,bsk->ajbk',Y.conj(),p,Y)
        if scalar:
            R=np.trace(R,axis1=1,axis2=3)[:,None,:,None]
        T0,L0=arrays(x,[0]*20)
        Q=R.repeat(4,axis=0).repeat(4,axis=2).reshape(n*d,n*d)
        tile=lambda B:np.kron(B,np.ones((d,d)))
        T=tile(T0)*Q/n
        L=tile(L0)*Q/n
        off+=np.linalg.norm(T*tile(extend(overlap<4)))**2
        tot+=np.trace(T).real
        F,G=matrix_log(T),matrix_log(L)
        A,B=T*tile(extend(mix)),L*tile(extend(mix))
        diff=np.trace(A@(matrix_log(A)-F))-np.trace(B@(matrix_log(B)-G))
        assert abs(diff.imag)<1.e-12
        gap+=diff.real
        energy+=np.sum(abs(F-G)**2*tile(extend(address(r))))
        s=np.repeat(all_signs[0],4*d)
        pivot+=np.trace((T-T*np.outer(s,s))@F).real
    assert abs(tot-1)<1.e-12
    ok=(name=='trace' or (name=='pair' and r==5))
    assert ok==(off<1.e-17)==(abs(gap)<1.e-12)==(energy<1.e-17)
    assert gap>=-1.e-13
    if ok:
        assert pivot<=2*x**3*atanh(x**3)+1.e-12
    return [r,x,name,*[f'{u:.10g}' for u in (np.sqrt(off),gap,energy,pivot)]]


if __name__=='__main__':
    raw()
    data=[test(r,x,k) for r in (4,5) for x in (.2,.6)
          for k in ('trace','plane','pair','rotated')]
    write('matrix','bits x algebra off_list_norm mixed_gap log_defect pivot_cost',data)
    print('Sixteen restricted density tests, including complex matrix blocks, passed.')
