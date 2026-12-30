"""Neutral couplings to pulsed pairs, without pure initialization.
Check the control marginals, the actual relative powers and the joint reversal.
"""
from itertools import combinations, product
from math import pi
import numpy as np
import sympy as sp
from encoder import partners, words, write
from program import power

sites=range(6)
distance=np.array([[len(set(A)-set(B)) for B in words] for A in words])
same_list=(distance==0)|(distance==3)
ids=[(0,)+partners(A) for A in words]
same_port=np.equal.outer(np.ravel(ids),np.ravel(ids))
identity=np.eye(20,dtype=int)


def codes(local):
    if local:
        return [tuple(int(j in A) for j in range(1,6)) for A in words]
    return [tuple(int(j in partners(A)) for j in range(1,5)) for A in words]


def signs(code):
    r=len(code[0])
    return 1-2*(np.array(code)@np.array(list(product((0,1),repeat=r))).T%2)


def exact():
    # A matched pulsed pair has no diagonal bias even though its off-diagonal is x/2.
    x=sp.Symbol('x',real=True)
    B=sp.Matrix([[1,x],[x,1]])/2
    a,b=sp.symbols('a b')
    assert (B*sp.diag(a,b)).trace()==(a+b)/2
    for local,target in ((True,identity),(False,same_list)):
        S=signs(codes(local))
        r=S.shape[1]
        assert np.array_equal(S@S.T,r*target)
        assert set(S.ravel())=={-1,1}
        assert sp.Matrix(S).rank()==(20 if local else 10)
    star5=[u+(int(0 in A),) for A,u in zip(words,codes(False))]
    assert np.array_equal(signs(star5)@signs(star5).T,32*identity)
    # Covers even the choice of which sites see a zero-overlap tag.
    good=[]
    for k in range(7):
        for marked in combinations(sites,k):
            if all(set(pair)&set(marked) for pair in combinations(sites,2)):
                law=[tuple(j in A for j in marked) for A in words]
                assert len(set(law))==20
                good.append(marked)
    assert len(good)==7 and min(map(len,good))==5
    print('Five local phase tags give a trace. Four comparison tags leave only complements.')
    print('All 64 choices of tagged sites checked. Exactly seven cover every exchange.')


def witness():
    C=sp.Matrix((distance==3).astype(int))
    Z=sp.diag(*[1 if 0 in A else -1 for A in words])
    I=sp.eye(20)
    assert C**2==I and C.trace()==0 and Z*C*Z==-C
    x=sp.Symbol('x',real=True)
    D=(I+x**3*C)/20
    assert (D+Z*D*Z)/2==I/20
    assert sp.trace(D*C)==x**3 and sp.trace(Z*D*Z*C)==-x**3
    assert sp.trace(D*(I+C)/2)==(1+x**3)/2
    # Tracing out any one of the six sites removes every entry of C.
    for j in sites:
        for a,A in enumerate(words):
            for b,B in enumerate(words):
                if (j in A)==(j in B):
                    assert C[a,b]==0
    print('The complement test detects the cubic difference invisible on every proper subset.')


def coupled():
    rng=np.random.default_rng(441)
    rows=[]
    H=np.eye(4)-np.ones((4,4))/2
    for local in (True,False):
        c=codes(local)
        r=len(c[0])
        S=signs(c)
        for x in (.01,.05,.2,.5,.8):
            rho=x**distance/20
            B=np.array([[1,x],[x,1]])/2
            E=np.ones((1,1))
            for j in range(r):
                E=np.kron(E,B)
            assert abs(np.trace(E)-1)<1e-14
            tags=E.diagonal()
            D=rho*((S*tags)@S.T)
            assert np.allclose(D,identity/20 if local else rho*same_list)
            td=np.sum(abs(np.linalg.eigvalsh(D-identity/20)))/2
            assert abs(td-(0 if local else x**3/2))<1.e-13
            norms=[]
            # Use the entire data and pointer corner without pinching the data.
            M=np.kron(D,np.ones((4,4)))/4
            T=M*(same_port+x*(1-same_port))
            L=M*same_port
            for f in (.1,.5,1.0,1.6):
                t=pi*f/np.log1p(4*x/(1-x))
                U=power(T,t)@power(L,-t)/np.exp(1j*t*np.log1p(-x))
                V=np.eye(4)+(np.exp(1j*pi*f)-1)*np.ones((4,4))/4
                delta=np.linalg.norm(U-np.kron(identity,V),2)
                assert delta<1.e-10
                norms.append(delta)
                if f==1:
                    turn=U
            # Actual auxiliary state purified, unknown coherent word and reference.
            ev,Q=np.linalg.eigh(E)
            sq=(Q*np.sqrt(ev))@Q.T
            Y=rng.normal(size=(20,3))+1j*rng.normal(size=(20,3))
            Y/=np.linalg.norm(Y)
            init=np.einsum('ab,ij,k->akbij',Y,sq,np.eye(4)[0])
            diag=S[:,None,None,:,None]
            after=(turn@(init*diag).reshape(80,-1)).reshape(init.shape)*diag
            goal=np.einsum('ab,ij,k->akbij',Y,sq,H[:,0])
            reset=np.linalg.norm(after-goal)
            assert reset<1.e-10
            # Individual local port coordinates k=1,2,3 denote the ordered hits in S_A.
            rows.append(['local' if local else 'comparison',r,x,'%.12g'%td,
                         '%.3g'%max(norms),'%.3g'%reset])
    write('echo','coupling pairs x trace_distance max_clock_error reset_error',rows)
    print('40 full control-pointer cocycles and ten purified reset tests passed.')


if __name__=='__main__':
    exact()
    witness()
    coupled()
