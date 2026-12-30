"""Relative powers on the full 80-dimensional corner for every phase subgroup."""
import numpy as np
from blocks import words, ports, groups, codes, partition, good, write

I=np.eye(80)
R=I[:,::4]
D=np.array([[(a^b).bit_count()//2 for b in words] for a in words])
same=np.equal.outer(np.ravel(ports),np.ravel(ports))
hit=np.kron(np.eye(20),np.eye(4)-np.ones((4,4))/2)@R
overlap=np.array([[len(set(S)&set(T)) for S in ports] for T in ports])


def arrays(x,pi):
    control=x**D*np.equal.outer(pi,pi)
    expanded=np.kron(control,np.ones((4,4)))
    return expanded*(same+x*(1-same)), expanded*same


def power(a,t):
    v,u=np.linalg.eigh(a)
    assert min(v)>0
    return (u*np.exp(1j*t*np.log(v)))@u.T


def turn(x,pi,phase=np.pi):
    T,L=arrays(x,pi)
    t=phase/np.log1p(4*x/(1-x))
    return power(T,t)@power(L,-t)*np.exp(-1j*t*np.log1p(-x))


def witness(x,pi):
    T,L=arrays(x,pi)
    Y=turn(x,pi)@R
    delta=np.linalg.norm(Y-hit,2)
    defect=np.linalg.norm(Y.conj().T@T@Y-R.T@T@R,2)
    assert defect<1.e-11
    offdiag=R.T@T@R-hit.T@T@hit
    exact=x**D*np.equal.outer(pi,pi)*(1-x)*(4-overlap)/4
    assert np.max(abs(offdiag-exact))<2.e-14
    rho=(9+9*x+x*x)*(1+3*x)+3
    d=min(D[(overlap<4)&np.equal.outer(pi,pi)],default=0)
    lower=(1-x)*x**(d-1)/(8*rho) if d else 0
    assert delta>=lower-1.e-10
    assert (delta<1.e-9)==good(pi)
    return d,delta,lower


def run():
    rows,curves=[],[]
    results={}
    for r in (4,5):
        f=codes(r)
        for H in groups(r):
            pi=partition(f,H)
            d,delta,bound=witness(.2,pi)
            product=len(H)==2**sum(h.bit_count()==1 for h in H)
            assert d!=2 or not product
            results[r,d]=results.get((r,d),0)+1
            rows.append([r,' '.join(format(h,f'0{r}b') for h in sorted(H)),
                         int(product),d,f'{delta:.11g}',f'{bound:.11g}'])
    assert results=={(4,0):1,(4,1):66,(5,0):2,(5,1):342,(5,2):30}
    print('All 441 clocks checked at x=1/5. Three exact, 408 first-exchange, 30 second-exchange.')
    for x in (.0001,.0002,.0005,.001,.002,.005,.01,.02,.05,.1,.2,.4):
        row=[x]
        for r,h in ((4,1),(5,1),(5,7),(5,15)):
            d,delta,bound=witness(x,partition(codes(r),{0,h}))
            row.append(f'{delta:.11g}')
            if d==2 and x<=.01:
                assert delta<20*x
        curves.append(row)
    write('motion','bits subgroup coordinate first_distance error lower_bound',rows)
    write('scales','x comparison1 site1 site7 site15',curves)
    print('48 calibrated half-turn errors compared to the time-independent lower bound.')


if __name__=='__main__':
    run()
