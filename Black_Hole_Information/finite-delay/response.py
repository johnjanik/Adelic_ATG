"""Evaluate odd finite-delay signals and uniform polynomial envelopes.

A zero code means the sampled endpoint pair does not cross at that precision.
The score is already in the original source units. We never divide by a hit
probability or measure a position inside the pulse.
"""
import csv
from collections import defaultdict
from math import comb
import ctypes
import numpy as np
from draw import Path, argv, run, V, Z, BLOCKS
from energy import F, coupling


def writer(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(columns.split())
        out.writerows(rows)


def library(directory):
    lib=directory/'ratios.so'
    run(['g++','-std=c++17','-O3','-fPIC','-shared','-Wall','-Wextra',
         '../orbit-sum/couplings.cpp','-o',lib],check=True)
    fn=ctypes.CDLL(str(lib)).fill
    fn.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_double]
    fn.restype=None
    def matrix(pairs):
        n=pairs.shape[1]
        pairs=np.ascontiguousarray(pairs,dtype=np.uint64)
        assert np.max(pairs)<2**31
        m=np.zeros((len(pairs),n,n))
        fn(n,len(pairs),pairs.ctypes.data,m.ctypes.data,float(V[0]))
        return m
    return matrix


def histograms(directory):
    counts=defaultdict(dict)
    stats=[]
    for k in range(BLOCKS):
        with (directory/f'batch{k}').open() as stream:
            q,*row=next(stream).split()
            stats.append((float(q),*map(int,row)))
            for line in stream:
                count,n,*key=map(int,line.split())
                counts[n].setdefault(tuple(key),np.zeros(BLOCKS))[k]+=count
    return stats,counts


def batches(tables):
    for n,group in sorted(tables.items()):
        items=list(group.items())
        for start in range(0,len(items),2048):
            part=items[start:start+2048]
            counts=np.array([w for key,w in part])
            pairs=np.array([key[:2*n] for key,w in part]).reshape(-1,n,2)
            masks=[[bytes(key[i:i+n]) for i in range(2*n,len(key),n)] for key,w in part]
            assert (counts.sum(axis=1)>0).all()
            yield pairs,counts,masks


def adjoint(x):
    return x.conj().swapaxes(-1,-2)


def coefficients(d,eig,basis,low,high,s):
    # In the D basis the removed coherence is K D + D K - 2 K D K.
    W=(basis*np.exp(1j*s*eig[:,None,:]))@adjoint(basis)
    U=adjoint(W)
    K=U@(low[:,:,None]*W)
    T=U@(high[:,:,None]*W)
    A=K*d[:,None,:]
    M=A+adjoint(A)-2*(A@K)
    i,j=np.tril_indices(d.shape[1],-1)
    return 2*(M[:,i,j]*T[:,j,i]).imag


def weights(d,times):
    i,j=np.tril_indices(d.shape[1],-1)
    freq=np.log(d[:,i]/d[:,j])[:,:,None]
    return freq*np.sinc(freq*np.array(times)/np.pi)


def sample(d,eig,basis,low,high,ss,ts):
    sine=weights(d,ts)
    scale=(d*low).sum(axis=1)*high.sum(axis=1)
    assert scale.min()>0
    vals=[np.einsum('bi,bij->bj',coefficients(d,eig,basis,low,high,s),sine) for s in ss]
    return np.stack(vals,axis=1)/scale[:,None,None]


X=np.cos(np.pi*(np.arange(7)+.5)/7)
Y=np.cos(np.pi*(np.arange(4)+.5)/8)
S=1000+2*X
T=np.sqrt((1+Y)/2)/2
BOUND=.8
# Uniform absolute interpolation error for the normalized score.
REM=2.e-9


def bernstein(nodes,left=-1.,right=1.):
    n=len(nodes)-1
    # inverse of the Bernstein evaluation matrix for the specified subinterval
    t=(nodes-left)/(right-left)
    return np.linalg.inv(np.column_stack([comb(n,j)*t**j*(1-t)**(n-j) for j in range(n+1)]))


def extrema(d,eig,basis,low,high):
    grid=sample(d,eig,basis,low,high,S,T)
    coeff=bernstein(X)@grid@bernstein(Y).T
    lo=np.maximum(-BOUND,coeff.min(axis=(1,2))-REM)
    hi=np.minimum(BOUND,coeff.max(axis=(1,2))+REM)
    assert (lo<=hi).all()
    return lo,hi


def scores(pairs,masks,matrix):
    d=pairs[:,:,0]/pairs[:,:,1]
    assert np.all(np.diff(d,axis=1)>0) and np.all(d[:,-1]/d[:,0]<2.64)
    eig,basis=np.linalg.eigh(matrix(pairs))
    assert np.max(abs(eig))<.0261
    # Compute only distinct nonzero label configurations for each shape.
    owners=[]
    codes=[]
    first=[]
    last=[]
    n=d.shape[1]
    inactive=bytes(n)
    for k,row in enumerate(masks):
        ix={inactive:-1}
        for m in row:
            if m not in ix:
                ix[m]=len(codes)
                owners.append(k)
                codes.append(m)
        first.append(ix[row[0]])
        last.append(ix[row[-1]])
    lab=np.frombuffer(b''.join(codes),dtype=np.uint8).reshape(-1,n)
    data=d[owners],eig[owners],basis[owners],lab==0,lab==2
    lo,hi=extrema(*data)
    point=sample(*data,[998,1000,1002],[0.,.25,.5]).reshape(len(owners),-1)
    assert (lo[:,None]<=point+1.e-12).all() and (hi[:,None]>=point-1.e-12).all()
    lower=np.array([0. if inactive in row else np.inf for row in masks])
    upper=np.array([0. if inactive in row else -np.inf for row in masks])
    np.minimum.at(lower,owners,lo)
    np.maximum.at(upper,owners,hi)
    assert np.isfinite(lower+upper).all()
    point=np.vstack((point,np.zeros((1,9))))
    return np.column_stack([lower,upper,point[first],point[last]])


def analyze(directory):
    stats,table=histograms(directory)
    assert len({(r[0],r[1]) for r in stats})==1
    W=stats[0][0]/float(V[0]*Z[0]**2)
    per=stats[0][1]
    matrix=library(directory)
    moments=np.zeros((20,2,BLOCKS))
    for pairs,counts,masks in batches(table):
        vals=scores(pairs,masks,matrix)
        moments[:,0]+=vals.T@counts
        moments[:,1]+=(vals*vals).T@counts
    for k,row in enumerate(stats):
        print('Batch',k,*row[1:])
    print('Histogram keys',sum(map(len,table.values())))
    print('Proposal mass',f'{W:.13g}')
    writer('trials','block proposals eligible eight exact finest tail',[(k,*r[1:]) for k,r in enumerate(stats)])
    labels=['lower','upper']+[f'{m}_{s}_{t}' for m in ['eight','exact']
                 for s in (998,1000,1002) for t in ('0','25','50')]
    writer('moments','score block trials mass total squares',[
        [name,k,per,f'{W:.15g}',f'{a:.15g}',f'{b:.15g}']
        for name,sums in zip(labels,moments) for k,(a,b) in enumerate(sums.T)])
    report()


def report():
    with open('moments.csv') as f:
        rows=list(csv.DictReader(f))
    results=[]
    for k in range(0,len(rows),BLOCKS):
        group=rows[k:k+BLOCKS]
        N=sum(int(r['trials']) for r in group)
        W=float(group[0]['mass'])
        name=group[0]['score']
        mean=sum(float(r['total']) for r in group)/N
        ms=sum(float(r['squares']) for r in group)/N
        se=W*1e9*np.sqrt(max(0.,ms-mean*mean)/(N-1))
        block=[float(r['total'])/int(r['trials'])*W*1e9 for r in group]
        estimate=mean*W*1e9
        # log(1+x) >= x - .7 x^2 on |x|<=.4, applied with theta=1/2.
        radius=W*1e9*(12/(.5*N)+.7*.5*ms)+.0001
        results.append([name,*[f'{x:.8f}' for x in [estimate,se,radius,estimate-radius,estimate+radius,*block]]])
        print(name,*[f'{x:.6f}' for x in [estimate,se,radius]])
    writer('bounds','score estimate se radius lower upper batch0 batch1 batch2 batch3',results)


if __name__=='__main__':
    if len(argv)==1: report()
    else: analyze(Path(argv[1]).resolve())
