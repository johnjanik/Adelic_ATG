"""Check the signed reflection, its coherent lift and a literal three-partner code."""
from register import *


def exact():
    assert np.array_equal(twice.T@twice,4*I)
    assert np.array_equal(twice@np.diag([1,0,0,0])@twice,J)
    assert np.array_equal(twice@np.diag([-1,1,1,1])@twice,4*I-2*J)
    cols=[]
    for word,C in zip(words,ports):
        sites=sum(1<<j for j in C if j)
        layout=[sites]+[sites^(1<<j) for j in C[1:]]
        assert len(set(layout))==4
        assert [b.bit_count() for b in layout]==[3,2,2,2]
        for i,j in enumerate(C):
            # Complement all partner bits. Clear pivot exactly when the three are upper.
            b=(1<<j)^sites
            if b&sites==sites:
                b^=1
            assert b==layout[i]
            cols.append([format(word,'06b'),j,format(1<<j,'06b'),format(b,'06b'),b.bit_count()])
    assert len({(r[0],r[3]) for r in cols})==80
    write('permutation','data port input after_permutation occupation',cols)
    print('All 80 marked basis columns and integer reflection identities passed.')


def physical(C,phase):
    # Build the full six-bit controlled permutation, including inputs beyond
    # the selected corner, for each marked word and each retained address.
    label=np.arange(64)
    amp=np.ones(len(label),complex)
    for j in C[1:]:
        amp*=np.exp(1j*phase[j]*(1-2*((label>>j)&1)))
        label^=1<<j
    mask=np.ones(len(label),bool)
    for j in C[1:]:
        mask&=(label>>j)&1==1
    amp[mask]*=np.exp(1j*phase[0]*(1-2*(label[mask]&1)))
    label[mask]^=1
    assert sorted(label)==list(range(64))
    U=np.zeros((64,64),complex)
    U[label,np.arange(64)]=amp
    incols=[1<<j for j in C]
    L=U[:,incols]@H
    assert np.linalg.norm(L.conj().T@L-I)<2.e-14
    return L


def test():
    # The common address can be in a superposition, correlated with the data,
    # and purified by a further reference. Compare operators on every address.
    rng=np.random.default_rng(2801)
    settings=rng.uniform(-np.pi,np.pi,size=(5,20,6))
    settings[0]=0
    occupancy=np.array([j.bit_count() for j in range(64)])
    bank=[[physical(C,phase) for C,phase in zip(ports,setting)] for setting in settings]
    trials=[]
    for t in [0.,.37,np.pi/2,np.pi,4.1,2*np.pi]:
        prop=np.exp(1j*t*(occupancy-2))
        err=leak=hit=0.
        for block in bank:
            for L in block:
                y=prop[:,None]*L
                v=L.conj().T@y
                err=max(err,np.linalg.norm(v-target(t),2))
                leak=max(leak,np.linalg.norm(y-L@v,2))
                hit=max(hit,np.max(abs(v[1:,0]-v[1,0])))
        assert max(err,leak,hit)<1.e-13
        # Correlated five-address input with a seven-dimensional reference.
        ref=rng.normal(size=(5,20,4,7))+1j*rng.normal(size=(5,20,4,7))
        ref/=np.linalg.norm(ref)
        out=np.empty_like(ref)
        for b,block in enumerate(bank):
            for w,L in enumerate(block):
                out[b,w]=L.conj().T@(prop[:,None]*(L@ref[b,w]))
        ideal=np.einsum('ij,bwjk->bwik',target(t),ref)
        assert np.linalg.norm(out-ideal)<1.e-13
        trials.append([fmt(t),fmt(err),fmt(leak),fmt(hit),fmt(np.linalg.norm(out-ideal))])
    write('motion','angle max_error max_leak max_hit_spread reference_error',trials)
    print('Five address sectors and six wait angles checked, including a joint reference input.')


def calibration():
    # Positive boundary of the physical 80-dimensional pair.
    same=np.equal.outer(np.ravel(ports),np.ravel(ports))
    d=np.array([[(a^b).bit_count()//2 for b in words] for a in words])
    for x in [.2,.6,1/40000001]:
        F=x**d
        K=np.kron(F,J)
        # Multiply before scaling to limit roundoff at weak coherence.
        P=(x+(1-x)*same)*K
        Q=same*K
        Y=P-(1-x)*Q
        assert np.linalg.norm(Y-x*K)<1.e-13
        values,U=np.linalg.eigh(Y)
        assert np.max(abs(values[:60]))<1.e-13 and values[60]>1.e-10
        assert np.linalg.norm(U[:,60:]@U[:,60:].T-PI)<2.e-8
    print('The conditional support gives the same neutral reflection at three pulse coherences.')


if __name__=='__main__':
    exact()
    test()
    calibration()
