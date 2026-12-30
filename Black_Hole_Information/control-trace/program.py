"""Localized comparison with nontracial redundant memory and an inert reference."""
from sympy import Rational as F
import numpy as np
import sympy as sp
from encoder import words, labels, partners, route, write


def power(A,t):
    v,U = np.linalg.eigh(A)
    assert min(v)>0
    return (U*np.exp(1j*t*np.log(v)))@U.T


def matrix(A,B):
    return np.kron(A,B)


def redundant():
    c,s = F(3,5),F(4,5)
    M = sp.Matrix([[1+c*c,c*s],[c*s,s*s]])/2
    assert M.trace()==1
    assert M.det()==F(4,25)
    assert set(M.eigenvals())=={F(4,5),F(1,5)}
    assert M-sp.eye(2)/2 != sp.zeros(2)
    assert sum(abs(l-F(1,2)) for l in M.eigenvals())/2 == F(3,10)
    print('Redundant orientation program has trace distance 3/10 from uniform.')
    for x in (1.e-3,.05,.2,.7):
        W=(1-x)*np.eye(4)+x*np.ones((4,4))
        for R in (np.ones((1,1)), np.array(M,dtype=float)):
            T=matrix(np.eye(10)/10,matrix(R,W/4))
            L=matrix(np.eye(10)/10,matrix(R,np.eye(4)/4))
            for f in (.1,.5,1.,1.8):
                t=np.pi*f/np.log1p(4*x/(1-x))
                U=power(T,t)@power(L,-t)
                target=matrix(np.eye(len(T)//4),power(W,t))
                assert np.linalg.norm(U-target,2)<2.e-10
    print('32 local cocycles agree for minimal and nontracial programs.')


def clean():
    # Random pure inputs including a reference. Keep data explicitly indexed.
    rng=np.random.default_rng(1043)
    n=0
    data=[]
    for x in (.01,.2,.7):
        rho=np.array([[x**len(set(A)-set(B))/20 for B in words] for A in words])
        for overlap in (0.,.6,.8,1.):
            m=1 if overlap==1. else 2
            V=np.zeros((20,10*m))
            for i,A in enumerate(words):
                k=labels.index(route(partners(A)))
                V[i,k*m]=1.
                if 0 not in A and m==2:
                    V[i,k*m:k*m+m]=[overlap,np.sqrt(1-overlap**2)]
            G = V.T@np.diag(rho.diagonal())@V
            ev=np.linalg.eigvalsh(G)
            assert np.allclose(ev, [1/10]*10 if m==1 else sorted([(1+overlap)/20,(1-overlap)/20]*10))
            td=np.sum(abs(ev-1/len(ev)))/2
            assert abs(td-(0 if m==1 else overlap/2))<1.e-13
            assert np.allclose(np.trace(G.reshape(10,m,10,m),axis1=1,axis2=3),np.eye(10)/10)
            S=-sum(z*np.log2(z) for z in ev)
            data.append([x,overlap,m*10,f'{td:.8g}' if td>1.e-13 else '0',f'{S:.12g}'])
            for r in (1,3,20):
                Z=rng.normal(size=(20,r))+1j*rng.normal(size=(20,r))
                Z=Z/np.linalg.norm(Z)
                # Written codes and processor from list only
                amp=np.zeros((10,6))
                for B in labels:
                    k=labels.index(route(B))
                    amp[k,0]=.5
                    amp[k,list(B)]=-.5
                encoded=Z[:,:,None]*V[:,None,:]
                processed=encoded[:,:,:,None]*np.repeat(amp,m,axis=0)[None,None,:,:]
                # Inner product against the written code is the clean branch of the inverse.
                reset=np.einsum('irmj,im->irj',processed,V)
                assert abs(np.linalg.norm(reset)-1)<1.e-13
                assert np.allclose(reset[:,:,0],Z/2)
                for j in range(1,6):
                    expected=-Z*np.array([j in partners(A) for A in words])[:,None]/2
                    assert np.allclose(reset[:,:,j],expected)
                n+=1
    write('program','x orientation_overlap dimension trace_distance entropy_bits',data)
    print(n,'complex input and reference tests with program reset passed.')


def matching():
    # Rows of list[k] are the four processor coordinates of code m_{S_k}.
    active=np.array([labels.index(route(partners(A))) for A in words])
    projection=(active[:,None]==np.repeat(np.arange(10),4)[None,:]).astype(int)
    assert (projection.sum(axis=1)==4).all()
    assert (projection.sum(axis=0)==2).all()
    # Every extremal input word against the processor law has match mass 1/10.
    for row in projection:
        assert F(int(row.sum()),40)==F(1,10)
    coords=[(i,int(4*k+j)) for i,k in enumerate(active) for j in range(4)]
    assert len(set(coords))==80 and all(projection[q]==1 for q in coords)
    # On the incoherent reference with uniform data this lower bound is exact.
    assert sum(abs(F(int(x),80)-F(1,800)) for x in projection.flat)/2==F(9,10)
    print('The matching projection separates every processor slice by at least 9/10.')


if __name__=='__main__':
    redundant()
    clean()
    matching()
