"""Four ways to probe auxiliary signs. The phase write uses the X eigenbasis."""
from math import atanh
from core import bits, codes, I, n, np, words, row, score, space, turn, write, arrays


def weights(r,x):
    return np.array([((1+x)/2)**(r-s.bit_count())*((1-x)/2)**s.bit_count()
                     for s in space(r)])


def trials(r,h,x):
    f=np.repeat(codes(r),4)
    signs=np.repeat(bits(r),4,axis=1)
    p=weights(r,x)
    sgn=np.array([[(-1)**(s>>j&1) for s in space(r)] for j in range(r)])
    V=turn(x,row(r,h))
    transition=abs(V)**2
    T,L=arrays(x,[0]*20)
    P=p[np.arange(1<<r)^f[:,None]]
    written=P/n
    untagged=np.ones((n,1))*p/n
    # In the X basis the middle unitary moves (a,z) to (b,z+f_a+f_b).
    # In incoming label s=z+f_a its block is V, rebuilt independently here.
    joint_p=np.zeros_like(untagged)
    joint_q=np.zeros_like(untagged)
    previous=np.zeros(r)
    double=np.zeros(r)
    data=np.arange(n)
    for s in space(r):
        z=f^s
        u=sgn[:,z]
        joint_p[data,z]=transition@written[data,z]
        joint_q[data,z]=transition@untagged[data,z]
        previous+=p[s]*np.sum((u@transition)*signs,axis=1)/n
        double+=p[s]*np.sum((u@transition)*u,axis=1)/n
    assert np.max(abs(joint_p-written))<1.e-13
    assert np.max(abs(joint_q.sum(axis=1)-1/n))<1.e-13
    echo=sgn@joint_q.sum(axis=0)
    assert np.max(abs(previous-x*double))<1.e-12
    assert np.max(abs(previous-echo))<1.e-12
    C=score(r,V,x)
    assert abs(echo.mean()-C)<1.e-12

    # Repeated X on the written state, or a single final X without the write.
    # Check both on the actual coherent pulses and on the tracial input.
    def tests(rho):
        corr,raw=[],[]
        for j,S in enumerate(signs):
            nonselective=(rho+S[:,None]*rho*S[None,:])/2
            K=S[:,None]*(V.conj().T@(S[:,None]*V))
            c=np.trace(rho@K).real
            # Sequential signs use the Jordan product with the input state.
            zz=V@((S[:,None]*rho+rho*S[None,:])/2)@V.conj().T
            assert abs(np.dot(S,np.diag(zz)).real-c)<1.e-12
            corr.append(c)
            pinched=rho*np.equal.outer(f,f)
            # On an unwritten auxiliary, controlling V with independent random
            # signs on the other sites implements the same real echo.
            random=np.zeros_like(rho)
            for m in space(r):
                if m>>j&1:
                    continue
                Y=np.array([(-1)**(int(a)&m).bit_count() for a in f])
                random+=nonselective*np.outer(Y,Y)/(1<<(r-1))
            assert np.max(abs(random-pinched))<1.e-13
            raw.append(x*np.trace(random@K).real)
        return x*np.mean(corr),np.mean(raw)
    ct,ut=tests(T/n)
    cl,ul=tests(L/n)
    ci,ui=tests(I/n)
    assert abs(ci-C)+abs(ui-C)<1.e-12
    if r==5:
        assert abs(ul-C)<1.e-12
    else:
        pivot=np.repeat([(-1)**(a&1) for a in words],4)
        _,ref=tests(L*np.outer(pivot,pivot)/n)
        assert abs((ul+ref)/2-C)<1.e-12

    # Relative entropy is computed on the entire state via its unchanged
    # spectrum and on the auxiliary alone using its actual final probabilities.
    final=joint_q.sum(axis=0)
    work=np.sum((p-final)*np.log(p))
    marginal=np.sum(final*np.log(final/p))
    info=-np.sum(final*np.log(final))+np.sum(p*np.log(p))
    assert abs(work-marginal-info)<1.e-12
    assert abs(work-r*atanh(x)*(x-C))<1.e-12
    assert min(work,marginal,info)>-1.e-12
    writing=np.sum(written*np.log(written/untagged))
    assert abs(writing-r*atanh(x)*x*(1-signs.mean()))<1.e-12
    return [r,h,x,*[f'{z:.11g}' for z in (C,ct,cl,ut,ul,work,marginal,info,writing)]]


if __name__=='__main__':
    rows=[]
    for r in (4,5):
        for h in (0,1,3,7,(1<<r)-1):
            for x in (.05,.2,.45,.7):
                rows.append(trials(r,h,x))
    write('record','bits generator x score repeat_T repeat_L omit_T omit_L cost auxiliary information write_cost',rows)
    print('40 tests of the initial sign, exchange repetition and omitted write.')
    print('Written calibration is stationary in every case. Unwritten costs agree with the sign loss.')
    print('The original reference pulse and its pivot flip together give the exact unwritten score.')
