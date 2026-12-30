"""A sampled, reversible eight-tick clock. Check the physical pointer labels."""
from shared import *
from scipy.linalg import block_diag, eigh


def labels():
    rows=[]
    for word,C in zip(words,ports):
        bank={}
        for a in C:
            bank[0,0,a]=1<<a
            bank[6,0,a]=63^(1<<a)
        rest=iter(sorted(set(range(64))-set(bank.values())))
        for j in range(8):
            for m in range(2):
                for a in C:
                    if (j,m,a) not in bank:
                        bank[j,m,a]=next(rest)
                    rows.append([format(word,'06b'),j,m,a,format(bank[j,m,a],'06b')])
        assert sorted(bank.values())==list(range(64))
    write('labels','word tick memory port bank',rows)
    print('All 20 physical bijections checked, with one upper at entry and one hole at readout.')


def build(phi=0.,backwards=False):
    S,W,F=gates(phi,backwards)
    I=np.eye(16)
    # Edges act on the left. Last two combine gates for the return leg.
    edges=[S,W,F,F,W,S,F.conj().T@W@S,S@W@F.conj().T]
    A=[I]
    for gate in edges:
        A.append(gate@A[-1])
    assert np.linalg.norm(A[-1]-I)<1e-13
    B=block_diag(*A[:-1])
    powers=np.arange(-3,5)
    ft=np.exp(-2j*np.pi*np.outer(np.arange(8),powers)/8)/np.sqrt(8)
    H=(ft*powers)@ft.conj().T
    K=B@kron(H,I)@B.conj().T
    # K is in units of log(21/20). Check by diagonalizing the complete generator.
    vals,V=eigh(K)
    assert np.max(abs(vals-np.repeat(powers,16)))<1e-12
    def run(theta):
        return (V*np.exp(1j*theta*vals))@V.conj().T
    step=run(np.pi/4)
    for j,E in enumerate(edges):
        tgt=np.zeros((8,16,16),complex)
        tgt[(j+1)%8]=E
        assert np.linalg.norm(step[:,16*j:16*(j+1)]-tgt.reshape(128,16))<2e-12
    return run,A


def sample():
    embedded=np.eye(16)[:,[4*j+c for j in range(4) for c in range(2)]]
    rng=np.random.default_rng(512)
    state=rng.normal(size=(3,20,8,5))+1j*rng.normal(size=(3,20,8,5))
    state/=np.linalg.norm(state)
    for backwards in [False,True]:
        result=np.zeros_like(state)
        for idx,phi in enumerate([0.,.812,-2.17]):
            run,A=build(phi,backwards)
            S,W,F=gates(phi,backwards)
            assert np.linalg.norm(A[1]@embedded-kron(np.eye(8),np.array([[1.],[0.]]))@
                                  kron(np.eye(4),np.diag([1,np.exp(-1j*phi)])))<1e-13
            for j in range(2,5):
                assert np.linalg.norm(A[j]-np.linalg.matrix_power(F,j-2)@W@S)<1e-13
            desired=np.exp(1j*np.pi/2)*logical(-np.pi/2) if backwards else logical(np.pi/2)
            end=run(6*np.pi/4)[:,:16]@embedded
            block=end[96:112]
            assert np.linalg.norm(block-embedded@kron(desired,np.eye(2)))<2e-12
            assert np.linalg.norm(end[:96])+np.linalg.norm(end[112:])<2e-12
            result[idx]=np.einsum('ij,wjr->wir',embedded.T@block,state[idx])
            assert np.linalg.norm(run(2*np.pi)-np.eye(128))<5e-12
        target=np.einsum('ij,awjr->awir',kron(desired,np.eye(2)),state)
        assert np.linalg.norm(result-target)<1e-12
    print('Both directions, all 80 inputs, coherent flag levels, three addresses and five reference labels passed.')


def between():
    # Bright input, initially lower. Probability that the physical flag is lower.
    rows=[]
    for x in np.linspace(0,8,257):
        vals=[]
        for top in (4,12):
            k=np.array([-3,-2,-1,0,1,2,3,top])
            amps=np.exp(2j*np.pi*np.outer(x-np.arange(8),k)/8).mean(axis=1)
            assert abs(np.linalg.norm(amps)-1)<1.e-12
            vals.append(float((abs(amps[[0,1,5,6]])**2).sum()))
        rows.append([fmt(x),*map(fmt,vals)])
    write('between','tick wrong_flag alternate_wrong_flag',rows)
    assert all(float(rows[32*i][1])<1e-22 for i in [2,3,4])
    assert float(rows[72][1])<.07<.12<float(rows[72][2])
    print('Lower-level probabilities at tick 2.25 for two logarithms:',*rows[72][1:])
    print('Midpoint lower probability for the consecutive spectrum:',rows[80][1])


if __name__=='__main__':
    labels()
    sample()
    between()
