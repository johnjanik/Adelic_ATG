"""Independent checks of the sampler, cycle counting and validation tests."""
from integrate import (np,F,sys,csv,Path,histograms,positions,PLAN,mass,ANCHORS,MARKS,
                       label,loadlib,hamiltonian,conjugate,support,coupling,V,Z,output)
from arithmetic import joint,measure
from math import prod,sqrt
from scipy.linalg import expm

WITNESSES=['1 6/5 3/2 9/5','1 5/4 3/2 15/8','1 5/4 3/2 7/4 15/8']


def exact(r,t):
    p=prod(measure(i!=1,pair)[0] for i,pair in enumerate(zip(joint(r),joint(t))))
    return float(p/(V[0]*Z[0]**2))/mass((r.numerator,r.denominator))


def sampler(directory):
    matches=[]
    rows=[]
    for z in (*MARKS,(2,1),(3,2),(4,3),(5,4),(5,3)):
        probes=[q for q in [*ANCHORS,(4,5),(2,3),(3,5),(7,8),(10,9),(11,10)] if q!=z]
        hits=np.zeros(len(probes))
        n=PLAN[z]*1000000
        for key,val in histograms(directory,z):
            weights=val[:,:,0].sum(axis=1)
            for j,q in enumerate(probes):
                hits[j]+=weights@positions(key,q).any(axis=1)
        for (a,b),hit in zip(probes,hits):
            p=exact(F(*z),F(a,b))
            if p*n<25: continue
            score=(hit-n*p)/sqrt(n*p*(1-p))
            matches.append(abs(score))
            rows.append([label(z),F(a,b),int(hit),n,f'{hit/n:.10g}',f'{p:.10g}',f'{score:.5f}'])
    print('Domain intersections checked',len(matches),'largest absolute standardized residual',
          f'{max(matches):.4f}')
    assert max(matches)<5
    output('intersections','anchor additional hits draws proportion integral residual',rows)


def matrices(directory):
    build=loadlib(directory)
    for i,shape in enumerate(WITNESSES+['1 6/5 7/5','1 7/6 7/5','1 10/9 4/3 5/3 2']):
        levels=[F(q) for q in shape.split()]
        k=np.array([[(q.numerator,q.denominator) for q in levels]])
        d,l,q=hamiltonian(k,build)
        x=np.array(levels,float)
        G=np.array([[float(coupling(max(a/b,b/a))[0]) if a!=b else 0 for a in levels]
                    for b in levels])
        assert np.max(abs(G-build(k)[0]))<2e-16
        ratios=x[:,None]/x
        edge=lambda a: abs(ratios-float(a))<1e-12
        terms=sum(float(levels[j]) for j,r in enumerate(levels) for t in levels if
                  t/r in [F(*a) for a in ANCHORS])
        assert abs(terms-support(k)[0])<1e-13
        for s in [140,400,998,1000,1002]:
            U=expm(1j*s*G)
            R=U@np.diag(x)@U.conj().T
            H=U@np.diag(np.log(x))@U.conj().T
            J=conjugate(d,l,q,s)[0]
            assert np.max(abs(J-2*(R*H.T).imag))<1e-12
            assert np.max(abs(J+conjugate(d,l,q,-s)[0]))<1e-13
            assert abs(np.tril(J*np.log(ratios),-1).sum())<2e-13
            if i<3:
                a,b,c=[J[edge(F(*g))].sum() for g in MARKS]
                if s in [998,1000,1002]: assert a+b-c<0
                if s==1000:
                    f=list(csv.DictReader(open('witness.csv')))[i]
                    assert float(f['center_lo'])<a+b-c<float(f['center_hi'])
    print('Independent matrix exponentials, reversal, anchor counting and log cancellation passed.')


def validation():
    data=list(csv.DictReader(open('calibration.csv')))
    assert len(data)==22
    for r in data:
        if r['s']=='998': assert float(r['upper'])+1e-9<1/81
        if r['s']=='1002': assert float(r['lower'])-1e-9>1/81
    for r in csv.DictReader(open('sampling.csv')):
        if r['statistic']=='edge' and r['strength']=='140': assert float(r['lower'])>0
        if r['statistic'] in ('edge','loops') and r['strength']=='400':
            assert float(r['upper'])<0
    for r in csv.DictReader(open('uniform.csv')):
        if r['statistic'] in ['edge','larger']: assert float(r['upper'])<0
        else: assert float(r['lower'])>0
    print('All fixed validation predictions passed.')


if __name__=='__main__':
    directory=Path(sys.argv[1]).resolve()
    validation()
    matrices(directory)
    sampler(directory)
