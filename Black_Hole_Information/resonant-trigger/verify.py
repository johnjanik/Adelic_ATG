"""Numerical cross-checks of autonomous and modular-charge identities."""
from resources import write
import numpy as np
from math import pi
from scipy.linalg import expm, norm
from itertools import combinations

nu=np.log(1.5)
omega=np.log(1.05)
kron=np.kron
I=lambda n:np.eye(n,dtype=complex)
Q=np.diag([0.,1.])


def make_ladder(m,phi):
    # Levels 0 and m+1 are guards. j is the number of donors in their r state.
    L=m+2
    beta=np.sqrt(2/(m+1))*np.sin(np.arange(L)*pi/(m+1))
    beta[[0,-1]]=0
    shift=np.diag(np.ones(L-1),1)
    a=np.exp(1j*phi)
    R=np.block([[np.diag([1]+[0]*(L-1)),a.conjugate()*shift.T],
                [a*shift,np.diag([0]*(L-1)+[1])]])
    X=np.array([[0,a.conjugate()],[a,0]])
    K=omega*(kron(Q,I(L))+kron(I(2),np.diag(np.arange(L))))
    return L,beta,R,X,K


def ladder():
    rows=[]
    for m in [1,2,3,4,8,16,32,64,128,314,512,1024]:
        v=np.cos(pi/(m+1))
        e=2*np.sin(pi/(2*(m+1)))
        rows.append([m,f'{v:.12f}',f'{e:.12f}',f'{(1-v)/2:.12f}'])
        if m>314:
            continue
        for phi in (.0,.891):
            L,beta,R,X,K=make_ladder(m,phi)
            embed=kron(I(2),beta[:,None])
            assert norm(R@R-I(2*L))<1e-12 and norm(R@K-K@R)<1e-12
            assert norm(embed.conj().T@R@embed-v*X)<1e-12
            assert abs(norm(R@embed-embed@X,2)-e)<1e-12
    write('ladder','occupied_levels visibility joint_norm_error worst_lower_reduced_trace_distance',rows)
    print('Both flag directions, two address phases and the exact sine overlaps passed.')


def words():
    rng=np.random.default_rng(317)
    L,beta,R,X,K=make_ladder(8,-.761)
    # An arbitrary reference and superpositions of all words, logical ports and flag levels.
    state=rng.normal(size=(20,4,2,5))+1j*rng.normal(size=(20,4,2,5))
    state/=norm(state)
    actual=np.zeros((20,4,2,L,5),complex)
    target=np.zeros_like(actual)
    P=np.ones((4,4))/4
    for i,A in enumerate(combinations(range(6),3)):
        C=[0]+[j for j in range(1,6) if (j in A)!=(0 in A)]
        assert len(C)==4
        J=kron(I(8),beta[:,None])
        W=kron(I(4)-P,I(2))+kron(P,X)
        Rb=kron(I(4)-P,I(2*L))+kron(P,R)
        full=J@state[i].reshape(8,5)
        actual[i]=(Rb@full).reshape(4,2,L,5)
        target[i]=(J@W@state[i].reshape(8,5)).reshape(4,2,L,5)
        assert norm(Rb@Rb@full-full)<1e-12
    assert norm(actual-target)<=2*np.sin(pi/18)+1e-12
    print('All 80 directions, both flag levels and a five-dimensional reference passed.')


def autonomous():
    # A small subblock with two active sensor bits and the same smooth count dressing.
    # Adjust response thresholds for this toy matrix check only.
    L,beta,R,X,K=make_ladder(3,.319)
    P=np.ones((4,4))/4
    B=kron(P,(I(2*L)-R)/2)
    A=kron(I(4),K)
    assert norm(B@B-B)+norm(B@A-A@B)<1e-12
    Y=np.array([[0.,-1j],[1j,0.]])
    S=nu*(kron(Y,I(2))+kron(I(2),Y))/2
    # Zero response on 11 and full on 00. Intermediate response is one half.
    phase=np.diag([-1,1j,1j,1])
    d=len(B)
    V=kron(phase,B)+kron(I(4),I(d)-B)
    H0=kron(S,I(d))+kron(I(4),A)
    H=H0+kron(phase@S@phase.conj().T-S,B)
    assert norm(V@H0@V.conj().T-H)<1e-12
    assert norm(H@kron(I(4),A)-kron(I(4),A)@H)<1e-12
    for ratio in [.19,.5,1.,1.69,2.]:
        t=ratio*pi/nu
        actual=expm(1j*t*H)
        assert norm(actual-V@expm(1j*t*H0)@V.conj().T,2)<3e-12
        # Direct output from a balanced bright-dark input. Keep the two flag
        # levels accessible. Test real and imaginary parts of the coherence.
        b=np.ones(4)/2
        dark=np.array([1.,-1.,0.,0.])/np.sqrt(2)
        lo=np.array([1.,0.])
        sensor=np.array([1.,-2j,3j,-1.])/np.sqrt(15)
        free=expm(1j*t*S)
        z=np.vdot(free@sensor,phase@free@phase.conj().T@sensor)
        state=kron(sensor,kron((b+dark)/np.sqrt(2),kron(lo,beta)))
        final=kron(I(4),expm(-1j*t*A))@actual@state
        O=2*kron(I(4),kron(np.outer(dark,b),kron(X,I(L))))
        upper=kron(I(4),kron(I(4),kron(Q,I(L))))
        assert abs(2*np.vdot(final,upper@final)-(1-z.real)/2)<1e-12
        assert abs(np.vdot(final,O@final)-np.cos(pi/4)*(1-z)/2)<1e-12
        if ratio==1.:
            assert norm(actual[:d,-d:]-(I(d)-2*B)@expm(1j*t*A))<2e-12
        if ratio==2.:
            assert norm(actual[-d:,-d:]-expm(1j*t*A))<2e-12
    print('Joint phase and population identity at five times with noncommuting sensor effects passed.')
    # A common conserving reversal cancels the elapsed phase of the loaded flag.
    W=I(d)-2*B
    t=pi/(2*omega)
    wait=expm(1j*t*A)
    assert norm(W@wait@W-wait)<1e-12
    print('160-dimensional static generator, exact switch, recurrence and phase cancellation passed.')


def phase_banks():
    # Independent, noncommuting finite matrices test the polar sign and its energy kernel.
    from scipy.linalg import eigh
    rt,ut=1.5,10/7
    L=np.array([[0.,1.],[0.,0.]])
    for n in range(1,4):
        A=sum(kron(kron(I(2**j),L),I(2**(n-j-1))) for j in range(n))/n
        J=np.diag([j.bit_count() for j in range(2**n)])
        B=kron(A,A.conj().T)
        K=kron(np.log(rt)*J,I(len(J)))+kron(I(len(J)),np.log(ut)*J)
        H=kron(Q*omega,I(len(K)))+kron(I(2),K)
        Y=kron(L.conj().T,B)+kron(L,B.conj().T)
        assert norm(H@Y-Y@H)<1e-12
        a,v=eigh(Y)
        R=(v*np.where(a<-1e-10,-1,1))@v.conj().T
        assert norm(R@R-I(len(R)))<1e-11
        assert norm(R@H-H@R)<1e-11
        for z in [0.1,.35,.5]:
            rho=np.array([[.5,z],[z,.5]])
            supply=rho
            for _ in range(2*n-1):
                supply=kron(supply,rho)
            X=kron(L+L.T,I(len(K)))
            err=(X-R)@(X-R)
            worst=np.linalg.eigvalsh(np.einsum('iajb,ba->ij',err.reshape(2,len(K),2,len(K)),supply))[-1]
            variance=(1+.5/(n*z*z))**2-1
            assert worst<8*variance
    print('Collective sign conservation, kernel convention and mixed-state checks passed.')


if __name__=='__main__':
    ladder()
    words()
    autonomous()
    phase_banks()
