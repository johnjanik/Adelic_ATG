"""Optional search for a dual certificate. The checker tests its output exactly."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from check_continuous import weights,D
import json
n=int(sys.argv[1]) if len(sys.argv)>1 else 48
c=10**6
w=weights(n)
# Allow redistribution of each edge among all its multiples in 1..n.
edges=[(a*k-1,b*k-1,a-1,b-1) for a,b in w for k in range(2,n//a+1)]
i,j,k,l=np.array(edges).T
A=np.zeros((n,n))
for (a,b),(s,r) in w.items():
    A[a-1,b-1]=A[b-1,a-1]=s*c/D
sg=np.ones(n)
for p in [3,5,13,17,19,29,31,37,43,53,59,71]:
    m=p
    while m<=n:
        sg[m-1::m]*=-1
        m*=p
x=np.r_[-(A@sg)*sg,np.zeros(len(i))]
def matrix(x):
    mat=A+np.diag(x[:n])
    np.add.at(mat,(k,l),-x[n:])
    mat[i,j]+=x[n:]
    return np.tril(mat)+np.tril(mat,-1).T
def cost(x,temp):
    mat=matrix(x)
    d,v=np.linalg.eigh(mat)
    prob=np.exp((d[0]-d)/temp)
    y=x[:n].sum()+n*(-d[0]+temp*np.log(sum(prob)))
    G=(v*(-n*prob/sum(prob)))@v.T
    return y,np.r_[1+np.diag(G),2*(G[i,j]-G[k,l])]
for t in [1,.1,.01,.001,.00005]:
    res=minimize(cost,x,args=(t,),jac=True,method='L-BFGS-B',options=dict(maxiter=2000,ftol=2.e-14,maxcor=30))
    x=res.x
    d=np.linalg.eigvalsh(matrix(x))
    print(t,res.nit,d[0],(x[:n].sum()-n*d[0])/(2*c),flush=True)
x[:n]+=-d[0]+1.e-5
b=np.round(x*D/c).astype(np.int64).tolist()
obj={'size':n,'scale':D,'diag':b[:n],'redirect':[[int(a+1),int(z+1),val] for a,z,val in zip(i,j,b[n:])]}
Path('matrix'+str(n)+'.json').write_text(json.dumps(obj,indent=1)+'\n')
