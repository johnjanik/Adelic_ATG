"""Four-site rates and two autonomous unitary controls.

The finite controls separate preservation of occupation, preservation of X
and simultaneous alignment. All information figures use bits.
"""
from itertools import product,combinations
from math import comb,sqrt
import numpy as np
from scipy.special import logsumexp
from scipy.stats import binom
from dynamics import save,Q,V,observables
from resources import binary_h


def equal_energy_reflection():
    # Only the 0<lambda<1 spectral part of symmetrizer + terminal projection.
    worst=0.
    tests=0
    for n in range(1,10):
        for k in range(n+1):
            words=[set(w) for w in combinations(range(n),k)]
            d=len(words)
            dicke=np.ones(d)/sqrt(d)
            p=np.outer(dicke,dicke)
            for j in range(n+1):
                x=set(range(j))
                good=np.array([int(len(x^z)==abs(j-k)) for z in words])
                target=good/np.sqrt(good.sum())
                vals,vec=np.linalg.eigh(p+np.diag(good))
                active=vec[:,(vals>1e-9)&(vals<1-1e-9)]
                assert active.shape[1]==int(good.sum()<d)
                result=dicke-2*active@(active.T@dicke)
                err=np.linalg.norm(result-target)
                worst=max(worst,err)
                assert err<1e-11
                if good.sum()<d:
                    assert abs(vals[np.sum(vals<1.e-9)]-
                               (1-sqrt(good.sum()/d)))<1e-12
                tests+=1
    print("Symmetric reflections verified on",tests,"occupation blocks, residual below 1e-11")


def cycle(x,y,inverse=False):
    # Suppress one minority and one majority sign at a time on a circle.
    active=[i for i,(a,b) in enumerate(zip(x,y)) if a!=b]
    x1,y1=list(x),list(y)
    first=int(sum(x)<=sum(y))^int(inverse)
    while active:
        for l,i in enumerate(active):
            j=active[(l+1)%len(active)]
            if x[i]==first and x[j]!=first:
                for t in (i,j):
                    x1[t],y1[t]=y[t],x[t]
                active=[t for t in active if t not in (i,j)]
                break
        else:
            break
    return tuple(x1),tuple(y1)


def cycles():
    count=0
    for n in range(1,9):
        for bits in product(range(2),repeat=2*n):
            x,y=bits[:n],bits[n:]
            a,b=cycle(x,y)
            assert (sum(a),sum(b))==(sum(x),sum(y))
            assert cycle(a,b,True)==(x,y)
            assert sum(i!=j for i,j in zip(x,b))==abs(sum(x)-sum(y))
            assert [i!=j for i,j in zip(a,b)]==[i!=j for i,j in zip(x,y)]
            count+=1
    print("Cyclic reversible comparison against old X verified on",count,"word pairs")


def spectators(n,r):
    # forward (c+1)(e+1)/N^3, backward r(a+1)(b+1)/N^3
    # at the current state, a,b opposite disagreements and c,e equal positions.
    k=np.arange(n+1)
    prob=binom.pmf(k,n,Q)
    j=k[:,None]
    height=np.minimum(np.minimum(j,k),n-np.maximum(j,k))
    mean=np.zeros(n+1)
    zero=np.zeros(n+1)
    for m in range(n+1):
        w=r**np.arange(m+1)
        mean[m]=w@np.arange(m+1)/w.sum()
        zero[m]=1/w.sum()
    return observables(n,k,prob,prob@(np.minimum(j,k)-mean[height]),prob@zero[height]@prob)


def check_spectators():
    # Explicitly enumerate available spectators relative to a candidate
    # correcting edge. Check the sum of the reverse rates over the adjacent shell.
    r=40/41
    for n in range(2,8):
        for j in range(1,n):
            x=tuple(int(i<j) for i in range(n))
            down=np.zeros((n+1,n+1))
            up=np.zeros_like(down)
            for y in product((0,1),repeat=n):
                k=sum(y)
                types=list(zip(x,y))
                a,b,c,e=(types.count(z) for z in [(1,0),(0,1),(1,1),(0,0)])
                m=min(a,b)
                for i in range(j):
                    for l in range(j,n):
                        if y[i]==y[l]:
                            continue
                        other=[t for h,t in enumerate(types) if h not in (i,l)]
                        good=(other.count((1,1))+1)*(other.count((0,0))+1)
                        bad=(other.count((1,0))+1)*(other.count((0,1))+1)
                        if y[i]==0:
                            assert good==(c+1)*(e+1)
                            down[k,m]+=good
                        else:
                            assert bad==(a+1)*(b+1)
                            up[k,m]+=r*bad
            for k in range(1,n):
                a=min(j,k)
                size=np.array([comb(j,a-m)*comb(n-j,k-a+m)
                               for m in range(min(a,n-max(j,k))+1)])
                np.testing.assert_allclose(up[k,:len(size)-1]/size[:-1],
                                           r*down[k,1:len(size)]/size[1:],rtol=1e-13)
    print("Four-site rates agree on adjacent sectors through n=7")


if __name__=="__main__":
    equal_energy_reflection()
    cycles()
    check_spectators()
    rows=[]
    for n in (8,32,128,512,1024):
        for r in (40/41,.5,1.):
            row=spectators(n,r)
            rows.append([n,r,*row])
            if r==40/41 or n==1024:
                print(f"Spectators n={n} r={r:.8g}: mismatch {row[1]:.9g}, "
                      f"complete {row[2]:.9g}, response {row[3]:.9g}")
    save("spectators.csv","n reverse contrast mismatch probability_complete response_bits gap_bits",rows)
    data=[]
    for n in (3,6,12,24,48,96,192,384,768):
        p=binom.pmf(np.arange(n+1),n,Q)
        nz=p[p>0]
        entropy=-nz@np.log2(nz)
        data.append([n,(n*binary_h(Q)-entropy)/n,1/sqrt(comb(n,n//2))])
    save("reflection.csv","n coherence_bits_per_site smallest_nontrivial_spectral_gap",data)
