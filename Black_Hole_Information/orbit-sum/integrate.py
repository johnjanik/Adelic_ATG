"""Integrate the full pulse matrix of each sampled orbit.

The source laws use the state on arms one and three and trace on arm two.
No sampled orbit is replaced by a union of separate triangles.
"""
import csv
import ctypes
import subprocess
import sys
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from sample import PLAN, BLOCKS, label
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase-memory'))
from energy import V, Z, coupling, state_mass

STRENGTHS=np.array([140,400,980,990,995,997,998,999,1000,1001,1002,1003,1005,1010,1200,1400])
ANCHORS=list(PLAN)[:-1]
MARKS=ANCHORS[:3]


def output(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def loadlib(directory):
    lib=directory/'couplings.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared','-Wall','-Wextra',
                    'couplings.cpp','-o',lib],check=True)
    fn=ctypes.CDLL(str(lib)).fill
    fn.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_void_p,
                 ctypes.c_void_p,ctypes.c_double]
    fn.restype=None

    def matrix(pairs):
        n=len(pairs[0])
        pairs=np.ascontiguousarray(pairs,dtype=np.uint64)
        assert np.max(pairs)<2**31
        m=np.zeros((len(pairs),n,n))
        fn(n,len(pairs),pairs.ctypes.data,m.ctypes.data,float(V[0]))
        return m

    for z in [*ANCHORS,(9,4),(19,17),(121,103),(7,1),(13,8)]:
        val=matrix([[(1,1),z]])[0,0,1]
        lo,hi=map(float,coupling(F(*z)))
        assert lo-1e-16<=val<=hi+1e-16
    return matrix


@lru_cache(None)
def mass(z):
    return float(sum(state_mass(F(*z)))/2) if z!=(1,1) else 1.


def histograms(directory,z):
    # Shape histogram per independent replicate. Retain the phase sums
    # and second moments for the first doubling experiment.
    first=z==(2,1)
    ncols=5 if first else 1
    tables=defaultdict(dict)
    for block in range(BLOCKS):
        with (directory/f'row{label(z)}-{block}').open() as f:
            for line in f:
                row=line.split()
                key=tuple(map(int,row[ncols:]))
                n=len(key)//2
                assert len(key)==2*n
                if key not in tables[n]:
                    tables[n][key]=np.zeros((BLOCKS,ncols))
                tables[n][key][block]=list(map(float,row[:ncols]))
    for n,t in sorted(tables.items()):
        keys=np.array(list(t)).reshape(-1,n,2)
        data=np.array(list(t.values()))
        order=np.argsort(keys[:,:,0]/keys[:,:,1],axis=1)
        keys=np.take_along_axis(keys,order[:,:,None],axis=1)
        for i in range(0,len(t),4096):
            yield keys[i:i+4096],data[i:i+4096]


def positions(keys,z):
    a,b=z
    return keys[:,:,0]*b==keys[:,:,1]*a


def support(keys):
    # D is the sum of lower endpoint weights over all anchor occurrences.
    a,b=keys[:,:,0],keys[:,:,1]
    r=a/b
    n=r.shape[1]
    i,j=np.tril_indices(n,-1)
    u,w=a[:,i]*b[:,j],b[:,i]*a[:,j]
    g=np.gcd(u,w)
    pick=np.isin(10*(u//g)+w//g,[10*x+y for x,y in ANCHORS])
    # Numerators >7 have code >77. For a<=7 the code is injective.
    D=(r[:,j]*pick).sum(axis=1)
    return D


def hamiltonian(keys,matrix):
    d=keys[:,:,0]/keys[:,:,1]
    assert np.min(np.diff(d,axis=1))>0
    G=matrix(keys)
    w,q=np.linalg.eigh(G)
    return d,w,q


def conjugate(d,w,q,s):
    qt=q.transpose(0,2,1)
    u=(q*np.exp(1j*s*w[:,None,:]))@qt
    r=(u*d[:,None,:])@u.conj().transpose(0,2,1)
    h=(u*np.log(d)[:,None,:])@u.conj().transpose(0,2,1)
    # Matrix entry [i,j] is current into i from j.
    return 2*(r*h.conj()).imag


def ratio_entries(J,index,source,target):
    return J[index, target.argmax(axis=1), source.argmax(axis=1)]


def evaluate(directory,z,matrix):
    names=['up']
    if z in MARKS:
        names+=['edge','size3','larger']
    if z==(7,5):
        names+=['loops','isolated','overlaps']
    totals=np.zeros((len(STRENGTHS),len(names),BLOCKS,2))
    nseen=0
    top=0.
    for keys,data in histograms(directory,z):
        n=keys.shape[1]
        if n<3: continue
        D=support(keys)
        if z==(1,1):
            use=D==0
            if not np.any(use): continue
            keys,data=keys[use],data[use]
            D=(keys[:,:,0]/keys[:,:,1]).sum(axis=1)
        assert np.min(D)>0
        count=data[:,:,0]
        nseen+=int(count.sum())
        ix=np.arange(len(keys))
        unit=positions(keys,(1,1))
        target=positions(keys,z)
        assert np.all(unit.any(axis=1)&target.any(axis=1))
        d,w,q=hamiltonian(keys,matrix)
        for j,s in enumerate(STRENGTHS):
            J=conjugate(d,w,q,s)
            assert np.max(np.abs(J.sum(axis=2)))<5e-12
            vals=[np.tril(J,-1).sum(axis=(1,2))/D]
            if z in MARKS:
                edge=ratio_entries(J,ix,unit,target)
                assert np.max(abs(edge))<1.
                top=max(top,max(abs(edge)))
                vals.extend([edge,edge*(n==3),edge*(n>3)])
            if z==(7,5):
                score=np.zeros(len(keys))
                for mark in MARKS[:2]:
                    mid=positions(keys,mark)
                    score+=mid.any(axis=1)*(ratio_entries(J,ix,unit,mid)
                        +ratio_entries(J,ix,mid,target)-edge)
                assert np.max(abs(score))<9.
                vals.extend([score,score*(n==3),score*(n>3)])
            val=np.array(vals)
            totals[j,:,:,0]+=val@count
            totals[j,:,:,1]+=(val**2)@count
    print(label(z),'records contributing',nseen,'maximum observed marked edge',f'{top:.8f}',flush=True)
    return names,totals


def savepart(directory,z,matrix):
    names,sums=evaluate(directory,z,matrix)
    np.savez(directory/('sum'+label(z)),names=names,sums=sums)


def results(directory):
    table=[]
    raw=[]
    for z in PLAN:
        part=np.load(directory/('sum'+label(z)+'.npz'))
        n=PLAN[z]*1000000
        p=mass(z)
        for k,s in enumerate(STRENGTHS):
            for name,stats in zip(part['names'],part['sums'][k]):
                for b,(a,d) in enumerate(stats):
                    raw.append([label(z),s,name,b,n//BLOCKS,f'{p:.14g}',f'{a:.13g}',f'{d:.13g}'])
                a,d=stats.sum(axis=0)
                mean=a/n
                se=np.sqrt(max(0,d/n-mean**2)/(n-1))
                table.append([s,name,label(z),p*mean,p*se])
    output('moments','anchor strength statistic block draws source_mass sum sum_squares',raw)
    def collect(s,stat,weights=None):
        t=[(x*(weights[z] if weights else 1),y) for u,name,z,x,y in table if u==s and name==stat]
        return sum(x for x,y in t),np.sqrt(sum(y*y for x,y in t))
    def show(x):
        return [f'{w*1e9:.8f}' for w in x]
    rows=[]
    for s in STRENGTHS:
        a=[]
        for m in MARKS:
            a+=show(next((x,y) for u,name,z,x,y in table if u==s and name=='edge' and label(m)==z))
        weights={'65':1,'76':1,'75':-1}
        for stat in ['edge','size3','larger','loops','isolated','overlaps','up']:
            a+=show(collect(s,stat,weights if stat in ['edge','size3','larger'] else None))
        rows.append([s,*a])
        if s in [140,400,998,1000,1002]:
            print(s,*[f'{float(x):.5f}' for x in a])
    output('currents','strength '+' '.join(t+' '+t+'_se' for t in
          'c v y marked size3 larger loops isolated overlaps ascending'.split()),rows)


if __name__=='__main__':
    directory=Path(sys.argv[1]).resolve()
    if len(sys.argv)==2:
        matrix=loadlib(directory)
        for z in PLAN: savepart(directory,z,matrix)
    results(directory)
