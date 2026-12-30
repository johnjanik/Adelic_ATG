"""Timing and spectral obstructions. Arithmetic checks use integers or fractions."""
from fractions import Fraction as F
from math import gcd
from shared import write
from sweep import model
from starts import q
from source import coupling, ln, show

def lock():
    tested=nontrivial=0
    rows=[]
    for w in range(1,129):
        for L in range(w+1,w+129):
            tested+=1
            # A clean logical quarter on the initial sector forces this
            # congruence for a pair of rational energies.
            d=gcd(L,4*w)
            if w%d==0:
                nontrivial+=1
                a=pow(L//d,-1,4*w//d)*(w//d)%(4*w//d)
                assert (a*L-w)%(4*w)==0
                # All ratios for one logical eigenvalue return to phase 1 at d.
                assert (4*w//d)*d==4*w and d<=w
                for start in range(L):
                    assert ((start+d-1)//d*d)<=start+w
        rows.append([w,w+4,gcd(w+4,4*w),int(w%gcd(w+4,4*w)==0)])
    write('synchrony','wait_ticks total_ticks earlier_period congruence_solvable',rows)
    print('Schedules checked',tested,'phase-compatible cases',nontrivial)
    print('Every compatible case has an earlier return within the proposed loaded readings.')

def jacobi():
    for n in [16,32,64,128,256,512,1024]:
        _,zones=model(n)
        L=[int(x==2) for x in zones]
        assert L==L[::-1] and L[0]==0 and sum(L)>1
        assert sum(L[i]*L[i+1] for i in range(n))>=1
        # Constant shift 1/2 would contradict the first trace for even n,
        # and always contradict the centered second trace.
        assert 2*sum(L)!=n+1
        assert sum(L)-F(sum(L)**2,n+1)>0
    print('All seven tested chain sizes have a proper symmetric waiting region with consecutive sites.')
    lam=coupling(q)
    print('Conditional raw flip time / modular quarter-turn in',
          *show((ln(q,0)/lam[1],ln(q,1)/lam[0]),5))
    # At the first loaded boundary of the 1024-link chain the hop contains W.
    import math
    _,zones=model(1024)
    j=next(k for k,z in enumerate(zones) if z==2)
    x=math.log(21/20)*math.sqrt(j*(1025-j))/2
    print('First W edge at',j,'with dimensionless scale',f'{x:.7f}')

if __name__=='__main__':
    lock()
    jacobi()
