"""All-to-all autonomous contact on the measured binary levels, in gamma=1 time.

The full product input is used, including the two constant occupation shells.
J=|X|, K=|Y|, m is the smaller of the two opposite disagreement counts.
Summing the exchangeable shells avoids a simulation on 4**N states.
"""
from functools import lru_cache
from pathlib import Path
import csv
from math import comb, log2, sqrt
from itertools import product, combinations

import numpy as np
from scipy.linalg import expm
from scipy.special import rel_entr
from scipy.stats import binom

HERE=Path(__file__).resolve().parent
Q,P=2/3,1/2
V=Q*(1-Q)
TARGET=1/6


def save(name,header,rows):
    with (HERE/name).open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(header.split())
        w.writerows([f"{a:.14g}" for a in row] for row in rows)


def divergence(p,q):
    return (rel_entr(p,q)+rel_entr(1-p,1-q))/np.log(2)


def observables(n,k,prob,overlap,absorbed):
    # Under the reference, 'overlap' is E[sum X_i Z_i | K=k].
    b=k/n
    slopes=(overlap/n-Q*b)/V
    slopes[k==0]=0
    slopes[k==n]=0
    a=np.clip(b+slopes*(P-Q),0.,1.)
    loss=divergence(P,Q)-prob@divergence(a,b)
    slope=prob@slopes
    assert -1e-11<=loss<=divergence(P,Q)+1e-11
    assert divergence(Q+slope*(P-Q),Q)<=divergence(P,Q)-loss+1e-11
    return [slope,2*V*(1-slope),absorbed,TARGET-loss,loss]


def unconditional(n,r):
    """Stationary law via scaled recurrence. Only negligible binomial tails omitted."""
    k=np.arange(n+1)
    weights=binom.pmf(k,n,Q)
    keep=np.abs(k-n*Q)<=max(12,5.0*sqrt(n))
    # Hoeffding gives single-bank tail <= 2 exp(-50) before roundoff.
    k=k[keep]
    prob=weights[keep]
    assert abs(prob.sum()-1)<1e-11
    prob=prob/prob.sum()
    j=k[:,None]
    a=np.minimum(j,k)
    b=n-np.maximum(j,k)
    d=np.abs(j-k)
    term=np.ones_like(a,dtype=float)
    den=term.copy()
    avg=np.zeros_like(term)
    zero=term.copy()
    if r>0:
        for l in range(1,min(a.max(),b.max())+1):
            term*=r*(a-l+1)*(b-l+1)/(l*(l+d))
            den+=term
            avg+=l*term
            # A common scaling keeps ratios stable. Once the upper bound
            # on the next term is small and declining, later terms are negligible.
            if term.max()>1e100:
                c=np.maximum(den,1.)
                for z in (term,zero,avg,den):
                    z/=c
            if l>n*sqrt(r) and (term/den).max()<1e-20:
                break
    return observables(n,k,prob,prob@(a-avg/den),prob@(zero/den)@prob)


@lru_cache(maxsize=None)
def shell(n,j,k,r):
    a,b=min(j,k),n-max(j,k)
    m=np.arange(min(a,b)+1)
    d=abs(j-k)
    counts=[comb(j,a-i)*comb(n-j,k-a+i) for i in m]
    assert sum(counts)==comb(n,k)
    g=np.array(counts,float)
    p=g/g.sum()
    down=m*(m+d)/n
    up=r*(a-m)*(b-m)/n
    generator=np.diag(up[:-1],1)+np.diag(down[1:],-1)-np.diag(up+down)
    equilibrium=p*r**m
    equilibrium/=equilibrium.sum()
    assert np.max(abs(equilibrium@generator))<2e-13
    assert np.max(abs(generator.sum(axis=1)))<2e-13
    return p,generator


def finite(n,r,time):
    k=np.arange(n+1)
    prob=binom.pmf(k,n,Q)
    overlap=np.zeros_like(prob)
    absorbed=0
    for i in k:
        for j in k:
            p,g=shell(n,int(i),int(j),r)
            row=p@expm(g*time)
            assert abs(row.sum()-1)<1e-11 and row.min()>-1e-15
            overlap[i]+=prob[j]*(min(i,j)-row@np.arange(len(row)))
            absorbed+=prob[i]*prob[j]*row[0]
    return observables(n,k,prob,overlap,absorbed)


def direct(n,r,time):
    """Enumerate all contacts, independently of the shell formula."""
    words=list(product((0,1),repeat=n))
    index={word:i for i,word in enumerate(words)}
    w=np.array([Q**sum(y)*(1-Q)**(n-sum(y)) for y in words])
    signal=np.zeros_like(w)
    blank=np.zeros_like(w)
    mismatch=finished=0.
    for i,x in enumerate(words):
        g=np.zeros((len(w),len(w)))
        for j,y in enumerate(words):
            for a,b in combinations(range(n),2):
                if x[a]==x[b] or y[a]==y[b]:
                    continue
                z=list(y)
                z[a],z[b]=z[b],z[a]
                assert sum(z)==sum(y)
                rate=(1 if x[a]!=y[a] else r)/n
                g[j,index[tuple(z)]]+=rate
                g[j,j]-=rate
        row=w@expm(time*g)
        blank+=w[i]*row
        signal+=w[i]*(P/Q if x[0] else (1-P)/(1-Q))*row
        for z,b in zip(words,row):
            distance=sum(a!=c for a,c in zip(x,z))
            mismatch+=w[i]*b*distance/n
            finished+=w[i]*b*(distance==abs(sum(x)-sum(z)))
    np.testing.assert_allclose(blank,w,rtol=0,atol=5e-14)
    loss=divergence(P,Q)-sum(rel_entr(signal,w))/np.log(2)
    return [1-mismatch/(2*V),mismatch,finished,TARGET-loss,loss]


def controls():
    for n,r,t in product((2,3,4),(0.,.01,1.),(0.,.5,5.)):
        a=direct(n,r,t)
        np.testing.assert_allclose(a,finite(n,r,t),atol=3e-14,rtol=1e-13)
    print("27 full word generators agree with the occupation calculation")
    with (HERE.parent/"matched-pairs"/"alignment.csv").open() as f:
        for row in csv.DictReader(f):
            n=int(row["n"])
            vals=unconditional(n,0)
            assert abs(vals[3]-float(row["response_bits"]))<3e-12
    print("All 14 directed limits agree with the earlier independent-bank experiment")


if __name__=="__main__":
    controls()
    header="contrast mismatch probability_complete response_bits gap_bits"
    times=[0,.5,1,2,4,8,16,32,64,128,256]
    rows=[]
    for r in (0.,.01,40/41,1.):
        for time in times:
            row=finite(24,r,time)
            if r==1:
                assert abs(row[0])<1.e-11
            rows.append([24,r,time,*row])
        print(f"n=24, r={r:.9g}, t=256: contrast {row[0]:.10g}, response {row[3]:.10g} bits")
    save("transient.csv","n reverse time "+header,rows)
    rows=[]
    for b in range(2,11):
        n=2**b
        for exponent in (0,1,1.5,2,3):
            r=0 if exponent==0 else n**(-exponent)
            row=unconditional(n,r)
            rows.append([n,exponent,r,*row])
            if n in (64,1024):
                print(f"n={n}, r={r:.7g}, mismatch {row[1]:.7g}, "
                      f"complete {row[2]:.7g}, response {row[3]:.9g} bits")
    save("limits.csv","n power_zero_means_directed reverse "+header,rows)
