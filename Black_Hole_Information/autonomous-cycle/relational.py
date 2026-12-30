"""Stationary histories, transported memory and the remaining preparation cost."""
from shared import *
from ticks import build
from scipy.linalg import block_diag
from scipy.special import softmax


def history():
    rows=[]
    # Each word admits the same representation. Use a nonzero address phase.
    run,A=build(.91)
    B=block_diag(*A[:-1])
    k=np.arange(-3,5)
    weights=softmax(omega*k)
    ft=np.exp(-2j*np.pi*np.outer(np.arange(8),k)/8)/np.sqrt(8)
    chi=(ft*weights)@ft.conj().T
    U=run(.173)
    eye=np.eye(16)
    entry=eye[:,[4*j+c for j in range(4) for c in range(2)]]
    ready=entry@entry.T
    carried=B@kron(np.eye(8),ready)@B.conj().T
    rho=B@kron(chi,eye/16)@B.conj().T
    Pi=kron(bright,np.eye(4))
    Q=kron(np.eye(8),np.diag([0.,1.]))
    match=eye-(Pi-Q)@(Pi-Q)
    simple=block_diag(ready,eye-Q,match,match,match,eye-Q,ready,match)
    assert np.linalg.norm(carried-simple)<1e-12
    from shared import gates
    S,W,F=gates(.91)
    alt=[eye]
    for gate in [S,W,F.conj().T,F.conj().T,W,S,F@W@S]:
        alt.append(gate@alt[-1])
    altB=block_diag(*alt)
    assert np.linalg.norm(altB@kron(np.eye(8),ready)@altB.conj().T-simple)<1e-12
    assert np.linalg.norm(alt[6]@entry-entry@kron(dark-1j*bright,np.eye(2)))<1e-12
    assert np.linalg.norm(carried@U-U@carried)<1e-12
    assert np.linalg.norm(carried@rho-rho@carried)<1e-12
    assert np.linalg.norm(kron(np.eye(8),ready)@U-U@kron(np.eye(8),ready))>.1
    selected=carried@rho@carried
    assert abs(np.trace(selected)-.5)<1e-13
    assert np.linalg.norm(2*selected-B@kron(chi,ready/8)@B.conj().T)<1e-12
    # All 64 matrix units on the port and original flag. Verify each clock
    # diagonal and stationarity by using the eight single-frequency isometries.
    V=B@kron(ft,entry)
    assert np.linalg.norm(U@V-V*np.repeat(np.exp(.173j*k),8))<1e-12
    for j in range(8):
        sl=slice(16*j,16*j+16)
        internal=A[j]@entry
        assert np.linalg.norm(8*rho[sl,sl]-eye/16)<1e-13
        assert np.linalg.norm(16*selected[sl,sl]-internal@internal.conj().T/8)<1e-13
        pieces=V[sl].reshape(16,8,8)
        for a in range(8):
            for b in range(8):
                recovered=8*(pieces[:,:,a]*weights)@pieces[:,:,b].conj().T
                assert np.linalg.norm(recovered-np.outer(internal[:,a],internal[:,b].conj()))<1e-12
        p_memory=np.trace(ready@selected[sl,sl]).real*16
        rows.append([j,'0.125','0.5',fmt(p_memory)])
    write('stationary','tick reading_mass equilibrium_memory_zero selected_memory_zero',rows)
    # Difference between the sharp costs for timed and stationary preparations.
    sharp=np.log(8)+np.log(np.exp((k-np.mean(k))*omega).mean())
    print('Stationarity and 512 conditional matrix units verified at nonzero address phase.')
    print('The transported memory test accepts half of equilibrium.')
    print('The entropy cost difference before selecting a reading is',fmt(sharp),'nats.')


if __name__=='__main__':
    history()
