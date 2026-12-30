"""Auxiliary records in their X basis, including a reference purification."""
import numpy as np
from blocks import codes, write, space, partition
from motion import turn, arrays, R, hit


def weights(r,x):
    return np.array([((1+x)/2)**(r-z.bit_count())*((1-x)/2)**z.bit_count()
                     for z in space(r)])


def cases(r):
    for name,label in (
            ('separate', lambda z:z), ('whole', lambda z:0),
            ('one_live',lambda z:z>>1), ('top_only',lambda z:int(z==0)),
            ('total',int.bit_count), ('opposites',lambda z:min(z,z^((1<<r)-1)))):
        yield name, [label(z) for z in space(r)]


def check(r,x,name,pi):
    # In the X basis the write permutes z to z XOR f(A).
    f=codes(r)
    p=weights(r,x)
    assert np.isclose(p.sum(),1) and min(p)>0
    A=np.array([np.bitwise_xor(s,f) for s in space(r)])
    assert all(sorted(a)==list(space(r)) for a in A.T)
    T,L=arrays(x,[0]*20)
    clean=[]
    bare=0.
    for s,prob in enumerate(p):
        labels=np.array(pi)[A[s]]
        mask=np.equal.outer(labels,labels)
        keep=np.kron(mask,np.ones((4,4)))
        # Direct conditional expectation onto the given auxiliary blocks.
        X,Y=arrays(x,labels)
        assert np.allclose(X,keep*T) and np.allclose(Y,keep*L)
        tag=np.repeat(A[s]==0,4)
        bare=max(bare,prob*np.linalg.norm(X*(tag[:,None]!=tag[None,:]),2)/80)
        V=turn(x,labels)
        # The transported top event is simply s=0 here, so always reduces V.
        assert np.linalg.norm(V.conj().T@V-np.eye(80),2)<2.e-11
        if pi.count(pi[0])==1:
            for i in np.flatnonzero(A[s]==0):
                assert np.linalg.norm(V[:,4*i]-hit[:,i])<2.e-11
        clean.append(V)
    clean=np.stack(clean)
    mean=np.einsum('s,sij->ij',p,clean)
    # An initial purification uses sqrt(p_s) times an independent reference ket.
    diff=(clean-mean)@R
    rms=np.sqrt(np.linalg.norm(np.einsum('s,sij,sik->jk',p,diff.conj(),diff),2))
    target=np.max([np.linalg.norm(U@R-hit,2) for U in clean])
    assert (bare<1.e-12)==(pi.count(pi[0])==1)
    assert (rms<1.e-10)==(name not in ['top_only','total'])
    expected=name=='separate' or (r==5 and name=='opposites')
    assert (target<1.e-10)==expected
    if name=='one_live':
        assert np.linalg.norm(clean[0]-turn(x,partition(f,{0,1})),2)<1.e-10
    return [r,x,name,pi.count(pi[0]),f'{bare:.8g}',f'{rms:.8g}',f'{target:.8g}']


def readout(r,x):
    p=weights(r,x)
    f=codes(r)
    values=[]
    for i,j in ((a,b) for a in range(20) for b in range(a)):
        # Resolve the bare top projection during storage, forget its result and unwind.
        agree=sum(p[s] for s in space(r) if (s==f[i])==(s==f[j]))
        assert abs(agree-(1 if f[i]==f[j] else 1-p[f[i]]-p[f[j]]))<1e-14
        if f[i]!=f[j]:
            values.append((1-agree)/2)
    factor=np.sqrt(sum(1/p[z] for z in set(f)))
    return [r,x,f'{min(values):.9g}',f'{max(values):.9g}',f'{factor:.9g}']


if __name__=='__main__':
    table=[]
    tests=[]
    for r in (4,5):
        for x in (.01,.2,.6):
            table.extend(check(r,x,name,pi) for name,pi in cases(r))
            tests.append(readout(r,x))
    write('inclusions','bits x blocks size_top_block top_commutator reset_rms target_error',table)
    write('measurement','bits x min_distance max_distance amplification',tests)
    print('36 inclusions checked, with 864 auxiliary sectors and purified reversal.')
    print('Top-event stability alone and clean reversal alone each admit failures.')
    print('The reference error factor and 1140 two-word measurement effects verified.')
