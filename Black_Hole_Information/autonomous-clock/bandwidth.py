"""Autonomous simulation. Bounds use the full half diamond norm (diamond distance).
The program input is the same throughout. A charge cutoff concerns the simulator,
not the marked labels of the target.
"""
from common import *
from math import cos, pi, log, log2, ceil, sqrt
from scipy.linalg import expm

def check_cases():
    x=.2
    t=pi/(2*log(2))
    rows=[]
    for r,H,name,pi0 in cases():
        P,Q=arrays(x,pi0)
        A=logarithm(P)
        a=np.ptp(np.linalg.eigvalsh(A))
        b=np.ptp(np.log(np.linalg.eigvalsh(Q)))
        B=power(Q,-t)
        gamma=np.linalg.norm(A@B-B@A)/sqrt(n)
        assert good(pi0)==(gamma<1.e-11)
        # Check the small-s lower bound from the second moment.
        s=min(pi/(2*a),t)
        F=power(P,s)
        z=abs(np.trace(F@B@F.conj().T@B.conj().T))/n
        assert 1-z*z+2.e-12>=(2*s*gamma/pi)**2
        rows.append([r,name,*map(fmt,(a,b,gamma))])
    write('speed','bits subgroup width_A width_B gamma',rows)
    g=[float(row[-1]) for row in rows if float(row[-1])>1.e-11]
    assert len(g)==438
    print('Quarter-turn speed witness over 438 failures:',min(g),'to',max(g))


def sine(L):
    return np.r_[0.,np.sqrt(2/(L+1))*np.sin(pi*np.arange(1,L+1)/(L+1)),0.]

def explicit():
    # Direct finite implementation on a noncommuting three-level test system.
    # A is diagonal. Each of its last two levels owns a cyclic ladder.
    w=np.array([0.,.5,1.3])
    B=np.array([[.3,.1,.4j],[.1,.2,.7],[-.4j,.7,.6]])
    assert np.allclose(B,B.conj().T)
    for L in [3,6]:
        f=sine(L)
        c=np.kron(f,f)
        S=np.roll(np.eye(len(f)),1,axis=0)
        clock=np.arange(len(f))
        E=(w[1]*clock[:,None]+w[2]*clock).ravel()
        shifts=[np.eye(len(c)),np.kron(S,np.eye(len(f))),np.kron(np.eye(len(f)),S)]
        D=sum(np.kron(np.diag(np.eye(3)[i]),v) for i,v in enumerate(shifts))
        J=np.kron(np.eye(3),c[:,None])
        def evolution(t):
            return D.T@np.kron(expm(-1j*t*B),np.diag(np.exp(1j*t*E)))@D
        assert np.linalg.norm(evolution(1.7)-evolution(.9)@evolution(.8))<1.e-11
        for t in [.1,1.8,7.3]:
            U=np.diag(np.exp(1j*t*w))@expm(-1j*t*B)
            eta=c*np.exp(1j*t*E)
            Jt=np.kron(np.eye(3),eta[:,None])
            result=evolution(t)@J
            lam=cos(pi/(L+1))
            diag=np.diag([1,lam,lam])
            K=Jt.conj().T@result
            compact=diag@U@diag+(1-lam*lam)*np.diag([0,U[1,1],U[2,2]])
            assert np.linalg.norm(K-compact)<2.e-13
            assert np.linalg.norm(result-Jt@U,2)<=2*sqrt(2*(1-lam))
            weights=abs(U)**2/3
            got=sum(np.vdot(U,result.reshape(3,len(c),3)[:,j,:])*np.eye(len(c))[j]/3
                    for j in range(len(c)))
            expected=np.exp(1j*t*E)*sum(weights[j,k]*(shifts[j].T@shifts[k]@c)
                                        for j in range(3) for k in range(3))
            assert np.linalg.norm(got-expected)<1.e-12
            assert abs(entanglement_loss(weights,L)-(1-np.linalg.norm(got)**2))<1.e-12
    print('Direct three-level evolutions match their compact contractions and Choi fidelities.')


def entanglement_loss(weights,L):
    # The clock overlap is a product of one-axis overlaps at shifts 0, 1 or 2.
    c=sine(L)
    v=[1.,c[1:]@c[:-1],c[2:]@c[:-2]]
    e=np.eye(len(weights),dtype=int)[:,1:]
    h=(e[None,:,:]-e[:,None,:]).reshape(len(e)**2,-1)
    p=weights.ravel()
    assert abs(sum(p)-1)<1.e-12
    table=np.prod(np.take(v,abs(h[:,None,:]-h[None,:,:])),axis=2)
    return p@(1-table)@p


def example():
    P,Q=arrays(.2,partition(codes(5),{0,1}))
    t=pi/(2*log(2))
    vals,u=np.linalg.eigh(P)
    a=np.log(vals)
    groups=np.cumsum(np.r_[False,np.diff(a)>1.e-9])
    w=np.unique(groups)
    assert len(w)==8
    W=np.array([np.mean(a[groups==i]) for i in w])
    U=power(P,t)@power(Q,-t)
    A=logarithm(P)
    gamma=np.linalg.norm(A@U-U@A)/sqrt(n)
    b=np.ptp(np.log(np.linalg.eigvalsh(Q)))
    weights=abs(u.T@U@u)**2/n
    blocks=np.eye(len(w))[groups]
    weights=blocks.T@weights@blocks
    assert abs(np.sum(weights*(W[:,None]-W)**2)-gamma**2)<1.e-12
    data=[]
    for L in [4,8,16,32,64,128,256,512,1024,2048]:
        width=b+(L+1)*sum(W-W[0])
        s=min(1/width,pi/(2*np.ptp(a)),t)
        f=2*s*gamma/pi
        floor=(7*f/(8*(3+f)))**2/2
        loss=entanglement_loss(weights,L)
        bound=min(1,8*(1-cos(pi/(L+1))))
        assert 0<floor<=loss<=bound
        size=n*(L+2)**(len(w)-1)
        data.append([L,size,*map(fmt,(width,floor,loss,bound,loss*L**2))])
    write('ladder','length joint_dimension width lower_bound choi_loss upper_bound scaled_loss',data)
    print('Five pairs, first site open. Gap width',fmt(np.ptp(a)),'gamma',fmt(gamma))
    print('Ten lengths tested using the full 80-dimensional input, without assembling the product clock.')


if __name__=='__main__':
    check_cases()
    explicit()
    example()
