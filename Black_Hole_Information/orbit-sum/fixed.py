"""One common unread cut h>=1 and a single subsequent reading h>=3/2.

The full input density is h=(V/Z)^2 u_1 u_3. The cuts apply to every orbit.
This exploratory test uses new draws and reports standard errors only.
"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from integrate import (np, csv, Path, sys, subprocess, loadlib, PLAN, BLOCKS, mass,
                       label, support, hamiltonian, conjugate, output, F, V, Z, coupling)
from energy import ln,PI,lower

STEPS=[140,400,998,999,1000,1001,1002]


def weak():
    # Rectangle inside the five-position witness. A single triple suffices.
    left,right=F(509,1000),F(511,1000)
    down,up=F(919,1000),F(921,1000)
    assert F(82,100)<(V[0]/Z[1])**2/(right*up)
    assert (V[1]/Z[0])**2/(left*down)<F(83,100)
    assert F(1,2)<left<right<F(8,15) and F(9,10)<down<up<1
    t=F(15,8)
    p=ln(right/left,0)*(1/t-F(1,2))*ln(up/down,0)*(6/PI[1]**2)**2
    p/=4*V[1]*Z[1]**2*(105*8)**2
    m=F(5,4)
    kernel=2*((t-1)*ln(m,0)-(m-1)*ln(t,1))
    coefficient=p*kernel*coupling(t)[0]*coupling(m)[0]*coupling(t/m)[0]
    assert coefficient>0
    print('Cubic coefficient strictly above',lower(coefficient,36))


def draw(job):
    directory,z,k=job
    n=PLAN[z]*1000000//BLOCKS
    seed=157061100+1000*z[0]+10*z[1]+k
    factor=float((V[0]/Z[0])**2)
    with (directory/f'cut{label(z)}-{k}').open('w') as f:
        subprocess.run([directory/'fixed',*map(str,(*z,n,seed,factor))],stdout=f,check=True)


def batches(directory,z):
    tables=defaultdict(dict)
    for block in range(BLOCKS):
        with (directory/f'cut{label(z)}-{block}').open() as f:
            for line in f:
                count,*key=map(int,line.split())
                n=len(key)//2-1
                assert len(key)==2*n+2 and 0<key[-2]<key[-1]<n
                tables[n].setdefault(tuple(key),np.zeros(BLOCKS))[block]+=count
    for n,group in sorted(tables.items()):
        rows=np.array(list(group))
        weights=np.array(list(group.values()))
        pairs=rows[:,:-2].reshape(-1,n,2)
        order=np.argsort(pairs[:,:,0]/pairs[:,:,1],axis=1)
        pairs=np.take_along_axis(pairs,order[:,:,None],axis=1)
        for i in range(0,len(rows),4096):
            sl=slice(i,i+4096)
            yield pairs[sl],weights[sl],rows[sl,-2:]


def evaluate(directory,matrix,z):
    stats=np.zeros((len(STEPS),2,BLOCKS))
    for pairs,weights,cuts in batches(directory,z):
        denom=support(pairs)
        if z==(1,1):
            use=denom==0
            if not use.any(): continue
            pairs,weights,cuts=pairs[use],weights[use],cuts[use]
            denom=(pairs[:,:,0]/pairs[:,:,1]).sum(axis=1)
        assert np.min(denom)>0
        d,w,q=hamiltonian(pairs,matrix)
        cols=np.arange(d.shape[1])
        low=cols<cuts[:,0,None]
        high=cols>=cuts[:,1,None]
        mid=~(high|low)
        for j,s in enumerate(STEPS):
            J=conjugate(d,w,q,s)
            slope=-np.einsum('ki,kij,kj->k',high,J,low)
            other=np.einsum('ki,kij,kj->k',high,J,mid)
            assert abs(slope-other).max()<1e-12
            score=slope/denom
            stats[j,0]+=score@weights
            stats[j,1]+=(score*score)@weights
    n=PLAN[z]*1000000
    p=mass(z)*1.e9
    mean=stats[:,0].sum(axis=1)/n
    var=(stats[:,1].sum(axis=1)/n-mean*mean)/(n-1)
    return np.column_stack([p*mean,p*p*var,stats[:,0]*p*BLOCKS/n])


if __name__=='__main__':
    weak()
    directory=Path(sys.argv[1]).resolve()
    directory.mkdir(parents=True,exist_ok=True)
    if len(sys.argv)==2:
        subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','orbit.cpp',
                        '-o',directory/'fixed'],check=True)
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(draw,[(directory,z,k) for z in PLAN for k in range(BLOCKS)]))
    matrix=loadlib(directory)
    rows=[]
    values=sum(evaluate(directory,matrix,z) for z in PLAN)
    for s,(avg,var,*b) in zip(STEPS,values):
        assert abs(np.mean(b)-avg)<1.e-10
        row=[s,*[f'{x:.9f}' for x in [avg,np.sqrt(var),*b]]]
        print(*row)
        rows.append(row)
    output('fixed','strength response se block0 block1 block2 block3',rows)
