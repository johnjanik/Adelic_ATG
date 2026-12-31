"""Recompute the first doubling calibration with both address conventions."""
from integrate import (loadlib, PLAN, BLOCKS, histograms, positions, hamiltonian,
                       output, Path, sys, np)

# The table uses conditioning on the forward source. A predecessor
# contributes zero to all entries before forming the homogeneous ratio.
TEST=np.array([995,996,997,998,999,1000,1001,1002,1003,1004,1005])
N=PLAN[2,1]*1000000
center=np.array([0.,.16,1.08,1.92])


def prepare(directory):
    matrix=loadlib(directory)
    batches=[]
    for keys,data in histograms(directory,(2,1)):
        use=~positions(keys,(1,2)).any(axis=1)
        if not use.any(): continue
        keys,data=keys[use],data[use]
        d,w,q=hamiltonian(keys,matrix)
        x=positions(keys,(1,1)).argmax(axis=1)
        y=positions(keys,(2,1)).argmax(axis=1)
        ix=np.arange(len(x))
        batches.append((d,w,q,q[ix,x],q[ix,y],data))
    assert sum(a[-1][:,:,0].sum() for a in batches)<=N
    return batches


def evaluate(batches,s,eps):
    result=np.zeros((BLOCKS,4,2))
    for d,w,q,qx,qy,data in batches:
        u=np.exp(1j*s*w)
        x=np.einsum('ij,ikj->ik',u*qx,q)
        y=np.einsum('ij,ikj->ik',u*qy,q)
        a=(d*abs(x)**2).sum(axis=1)
        b=(d*abs(y)**2).sum(axis=1)
        z=(d*x*y.conj()).sum(axis=1)
        r,i=z.real[:,None],z.imag[:,None]
        n,c,t,cc,ct=data.transpose(2,0,1)
        t,ct=t*eps,ct*eps
        # Sum of each entry and its square over addresses of the same shape.
        result[:,0,0]+=(r*c-i*t).sum(axis=0)
        result[:,1,0]+=(i*c+r*t).sum(axis=0)
        result[:,0,1]+=(r*r*cc+i*i*(n-cc)-2*r*i*ct).sum(axis=0)
        result[:,1,1]+=(i*i*cc+r*r*(n-cc)+2*r*i*ct).sum(axis=0)
        for j,h in enumerate((a,b),2):
            result[:,j,0]+=h@n
            result[:,j,1]+=(h*h)@n
    return result


def ratio(a):
    r,i,l,h=np.moveaxis(a,-1,0)
    return (r*r+i*i)/(l*h)


def main(directory):
    batches=prepare(directory)
    rows=[]
    for eps in [1,-1]:
        est=[]
        for s in TEST:
            sums=evaluate(batches,s,eps)
            block=sums[:,:,0]*BLOCKS/N
            x,x2=sums.sum(axis=0).T/N
            se=np.sqrt((x2-x*x)/(N-1))
            # Two-sided nonasymptotic bounds in ideal independent sampling.
            # All centered entries are <=40 in absolute value, theta<=.02.
            m2=x2-2*x*center+center**2
            theta=.02
            loss=13/(N*theta)+1.3*theta*m2
            lower=ratio(np.r_[np.maximum(0.,np.abs(x[:2])-loss[:2]),x[2:]+loss[2:]])
            upper=ratio(np.r_[np.abs(x[:2])+loss[:2],x[2:]-loss[2:]])
            assert np.all(x[2:]>loss[2:])
            xb=ratio(block)
            est.append([s,ratio(x),*xb])
            rows.append([eps,s,*[f'{a:.12g}' for a in [*x,*se,*loss,ratio(x),lower,upper,*xb]]])
            if s in (995,996,997,1000,1003,1004,1005):
                print(eps,s,*[f'{t:.9f}' for t in (ratio(x),lower,upper)],flush=True)
        t=np.array(est)
        assert (np.diff(t[:,1:],axis=0)>0).all()
        roots=[np.interp(1/81,a,TEST) for a in t[:,1:].T]
        print('Local interpolation and four block estimates',eps,*[f'{r:.5f}' for r in roots])
    output('calibration','sign s real imag low high se_re se_im se_low se_high '
           'err_re err_im err_low err_high ratio lower upper block0 block1 block2 block3',rows)


if __name__=='__main__':
    main(Path(sys.argv[1]).resolve())
