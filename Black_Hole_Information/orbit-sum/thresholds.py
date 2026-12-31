"""Read the full geometry with two density thresholds. Post-validation estimates.

Use the original saved orbit histograms. This calculation is exploratory.
"""
from integrate import (np, csv, Path, sys, loadlib, PLAN, mass, histograms,
                       support, hamiltonian, conjugate, output, F, MARKS)


STEPS=[140,400,998,1000,1002]
GAPS=[np.log(a/b) for a,b in MARKS]
GRID=np.linspace(0.,np.log(2.),101)
LABELS=['ascending','c','v','y','integral']


def direct(matrix):
    # Integrate the slope of the actual dephased register over all cut cells.
    # The first threshold is a binary nonselective position measurement.
    # Read a second upper tail after a short delay using the prepared clock.
    count=0
    worst=0.
    for row in [t['order'] for t in csv.DictReader(open('witness.csv'))]+['1 6/5 7/5','1 7/6 7/5','1 10/9 4/3 5/3 2']:
        k=np.array([[[r.numerator,r.denominator] for r in map(F,row.split())]])
        d,w,q=hamiltonian(k,matrix)
        x=np.log(d[0])+1.2345
        for s in STEPS:
            u=(q[0]*np.exp(1j*w[0]*s))@q[0].T
            r=(u*d[0])@u.conj().T
            h=(u*x)@u.conj().T
            current=conjugate(d,w,q,s)[0]
            for gap in [0.,.01,*GAPS,np.log(2.)]:
                cuts=np.unique(np.r_[x,x-gap])
                slope=0.
                for left,right in zip(cuts,cuts[1:]):
                    t=(left+right)/2
                    high=x>=t
                    after=r*(high[:,None]==high[None,:])
                    change=1j*(h@after-after@h)
                    slope+=(right-left)*np.diag(change).real[x>=t+gap].sum()
                pred=np.tril(current*np.minimum(gap,x[:,None]-x[None,:]),-1).sum()
                worst=max(worst,abs(pred-slope))
                count+=1
    assert worst<1.e-13
    print(count,'integrals of dephased position slopes agree to within 1e-13.')


def sums(directory,matrix,z):
    main=np.zeros((len(STEPS),len(LABELS),2))
    grid=np.zeros((len(GRID),2))
    for keys,data in histograms(directory,z):
        n=keys.shape[1]
        if n<3: continue
        D=support(keys)
        if z==(1,1):
            use=D==0
            if not use.any(): continue
            keys,data=keys[use],data[use]
            D=(keys[:,:,0]/keys[:,:,1]).sum(axis=1)
        assert (D>0).all()
        d,w,q=hamiltonian(keys,matrix)
        i,j=np.tril_indices(n,-1)
        l=np.log(d[:,i]/d[:,j])
        count=data[:,:,0].sum(axis=1)
        for k,s in enumerate(STEPS):
            a=conjugate(d,w,q,s)[:,i,j]/D[:,None]
            def score(t):
                return np.array([t@count,(t*t)@count])
            main[k,0]+=score(a.sum(axis=1))
            for m,g in enumerate(GAPS,1):
                main[k,m]+=score((a*np.minimum(l,g)).sum(axis=1))
            main[k,-1]+=score(-.5*(a*l*l).sum(axis=1))
            if s==1000:
                for m,g in enumerate(GRID):
                    grid[m]+=score((a*np.minimum(l,g)).sum(axis=1))
    p=mass(z)*1.e9
    N=PLAN[z]*1000000
    for table in [main,grid]:
        mean=table[...,0]/N
        table[...,1]=p*p*np.maximum(0.,table[...,1]/N-mean**2)/(N-1)
        table[...,0]=mean*p
    return main,grid


if __name__=='__main__':
    directory=Path(sys.argv[1]).resolve()
    matrix=loadlib(directory)
    direct(matrix)
    main,grid=[sum(t) for t in zip(*(sums(directory,matrix,z) for z in PLAN))]
    prior={int(t['strength']):float(t['ascending']) for t in csv.DictReader(open('currents.csv'))}
    def pair(row):
        return [f'{row[0]:.9f}',f'{np.sqrt(row[1]):.9f}']
    rows=[]
    for s,values in zip(STEPS,main):
        assert abs(values[0,0]-prior[s])<1.e-7
        print(s,' '.join(f'{name} {a:.6f} ({np.sqrt(v):.6f})' for name,(a,v)
                         in zip(LABELS,values)))
        rows.append([s,*[x for entry in values for x in pair(entry)]])
    output('thresholds','strength '+' '.join(t+' '+t+'_se' for t in LABELS),rows)
    output('gap','gap response se',[[f'{g:.12g}',*pair(value)] for g,value in zip(GRID,grid)])
