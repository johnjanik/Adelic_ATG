"""The sharp upper comparison, decision loss, and reverse copy rate."""
from common import *
from scipy.linalg import eigvalsh


def scores(x,pi):
    a,c=1+3*x,1-x
    P,Q=states(x,pi)
    D=n*P[::4,::4]
    assert np.allclose(P-c*Q,(4*x/n)*V@D@V.T,atol=1.e-14)
    vals,U=np.linalg.eigh(P-c*Q)
    assert vals[60]>1.e-10 and np.max(abs(vals[:60]))<1.e-12
    # Bound roundoff in the range projector in units of its spectral gap.
    tol=200*np.finfo(float).eps*vals[-1]/vals[60]
    assert np.linalg.norm(U[:,60:]@U[:,60:].T-Pi)<tol<2.e-9
    assert abs(np.trace(Pi@P)-a/4)<1.e-12
    assert abs(np.trace(Pi@Q)-.25)<1.e-12
    X=P-a*Q
    C=(x/n)*D*missing
    assert np.linalg.norm(V.T@X@V-C)<2.e-13
    alpha=eigvalsh(P,Q)
    assert np.max(abs(alpha[:60]-c))<1.e-11
    high=alpha[-1]
    price=np.log2(high/a)
    assert high<=1+5*x+1.e-11
    decision=np.maximum(np.linalg.eigvalsh(X),0).sum()
    partial=np.maximum(np.linalg.eigvalsh(C),0).sum()
    assert partial<=decision+1.e-12
    assert np.linalg.norm(C)<np.sqrt(2)*partial+1.e-12
    ratio=np.trace(P@(logarithm(P)-logarithm(Q)))/binary(x)
    gap=np.linalg.norm(P@Q-Q@P)
    ok=good(pi)
    assert ok==(price<1.e-11)==(decision<1.e-11)==(partial<1.e-11)==(ratio<1+1.e-10)==(gap<1.e-11)
    if ok:
        return a,0.,0.,0.,1.
    return high,price,partial,decision,ratio


def run():
    rows=[]
    examples=[]
    x=.2
    for r,H,name,pi in cases():
        ok=good(pi)
        d=min(distance[(missing>0)&np.equal.outer(pi,pi)],default=0)
        data=scores(x,pi)
        if r==5 and H=={0,1}:
            assert abs(data[0]-(1+3*x+2*x*x))<1.e-13
            print("Five pairs, first site open:",*map(fmt,data))
        rows.append([r,name,int(ok),d,*map(fmt,data)])
        if r==5 and H in [{0,1},{0,7},frozenset(range(32))]:
            for z in (.01,.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9):
                examples.append([len(H) if len(H)>2 else max(H),z,*map(fmt,scores(z,pi))])
    header='alpha price_bits restricted_advantage advantage copy_ratio'
    write('comparison','bits subgroup success distance '+header,rows)
    write('examples','generator x '+header,examples)
    assert len(rows)==441 and sum(r[2] for r in rows)==3
    assert len(examples)==36
    for d in (1,2):
        part=[r for r in rows if r[3]==d]
        for j,k in enumerate(header.split(),4):
            a=[float(row[j]) for row in part]
            print('Distance',d,len(part),k,min(a),max(a))
    print('All 441 cases agree on lossless autonomy, the reverse order and the copy rate.')


if __name__=='__main__':
    run()
