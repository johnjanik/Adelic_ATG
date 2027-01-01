"""Reference-preserving arithmetic flags, and a growing classical preparation.

The 192-cell maps act on vectors of cell masses. No positivity claim for the
signed ATG matrices. The later channel is positive and uses real probabilities.
It is evaluated by summing conditional means, with no sampling of huge blocks.
"""
import csv
import sys
from fractions import Fraction as F
from math import sqrt, pi, log, exp, ceil, comb
from pathlib import Path

import numpy as np
from scipy.special import betaln

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"overlaps"))
from corner import GAMMA, cells

ETA=F(9,32)
FACTOR=2*GAMMA*float(ETA)
BIT=log(2)


def equalities(d,k):
    """d bins in each half band, k signed multiples of a (4,-9,5) move."""
    assert 32*abs(k)<=d
    one=np.ones(6*d,dtype=np.int64)
    t=np.repeat([25,20,16],2*d)
    bins=np.tile(np.arange(2*d),3)
    source=bins<d
    dest=bins<np.repeat(d-k*np.array([4,-9,5]),2*d)
    moved=np.flatnonzero(source!=dest)
    plus=moved[dest[moved]]
    minus=moved[~dest[moved]]
    assert len(plus)==len(minus)==9*abs(k)
    if k:
        assert (dest.astype(int)-source.astype(int))@(t*t)==-180*k
    idx=np.arange(6*d)
    idx[plus],idx[minus]=minus,plus
    eye=np.eye(6*d,dtype=np.int64)
    perm=eye[idx]
    n=np.zeros_like(eye)
    for rows in (plus,minus):
        if not len(rows):
            continue
        fixed=np.flatnonzero((source==dest)&(dest==dest[rows[0]]))
        pools={w:list(fixed[t[fixed]==w]) for w in (25,20,16)}
        for i in rows[:-1]:
            n[i,pools[t[i]].pop()]=1
            n[i,pools[t[idx[i]]].pop()]=-1
        n[rows[-1]]=-n[rows[:-1]].sum(axis=0)
    # N has disjoint row and column supports. Perm is an involution.
    assert not np.any(np.any(n,axis=0)&np.any(n,axis=1))
    a=(eye+n)[:,idx]
    inv=(eye-n)[idx]
    assert np.max(abs(a))==np.max(abs(inv))==1
    assert np.array_equal(a*source[None,:],dest[:,None]*a)
    assert np.array_equal(inv*dest[None,:],source[:,None]*inv)
    for v in (one,t):
        for m,start,end in [(a,source,dest),(inv,dest,source)]:
            assert np.array_equal(m@v,v) and np.array_equal(m.T@one,one)
            assert np.array_equal(m@(v*start),v*end)
    assert np.array_equal(perm@source,dest)
    if d==32:
        assert np.array_equal(a@inv,eye)
        print("Plus cells",dest.reshape(3,-1).sum(axis=1).tolist(),
              "negative entries",np.sum(a<0),"signed height 0")


def flags():
    for j in range(3):
        for k in range(-2**j,2**j+1):
            equalities(32*2**j,k)
    coords=[ETA*i/8 for i in range(-8,9)]
    psi,tau,s,flag=cells(coords)
    for u,ind in zip(coords,flag):
        z=2*ind-1
        assert max(abs(tau@z),abs(psi@z),abs((psi*s)@z+float(u)*GAMMA))<2e-15
    print(f"gamma {GAMMA:.12g}, endpoint gain per mean sign {FACTOR:.12g} nats")


def mean_abs(n):
    # E|S_n| for odd n
    assert n%2==1
    return n*exp(betaln(n/2,.5))/pi


def block(bound):
    n=max(1,ceil(pi/2*(bound/FACTOR)**2))
    n+=1-n%2
    a=mean_abs(n)
    assert a*FACTOR+1e-12>=bound
    return n,a


def stage(radius):
    """q0=1/2, p0=1/4. J has blank law 2^-j for j>=1."""
    n=0
    div=gain=0.
    total=pivot=0.
    for b in range(radius.bit_length()):
        hi=2**b
        size,a=block((hi-1)*BIT)
        n+=size
        for j in range(hi//2+1,hi+1):
            eps=(j-1)*BIT/(2*FACTOR*a)
            assert 0<=eps<=.5
            pj=0.
            for sign in (-1,1):
                # Integrate the three U cells separately for each majority.
                edges=[0.,.5-eps,.5+eps,1.]
                for left,right in zip(edges,edges[1:]):
                    if left==right:
                        continue
                    mass=(right-left)*2**(-j-1)
                    hit=right<=.5+sign*eps
                    tilt=1.5 if hit else .5
                    total+=mass*tilt
                    pj+=mass*tilt*hit
                    pivot+=mass*tilt*(not hit)
                    gain+=mass*(tilt-1)*sign*a*FACTOR/BIT
                    div+=mass*tilt*log(tilt)/BIT
            assert abs(pj-3*2**(-j-2))<1e-14
    tail=2.**(-radius)
    assert abs(total+tail-1)<1e-14 and abs(pivot-.25*(1-tail))<1e-14
    assert abs(div-(1-tail)*(.75*log(1.5)/BIT-.25))<1e-14
    assert abs(gain-.5*(1-(radius+1)*tail))<1e-12
    print(f"Radius {radius:2}, sign copies {n:12}, tail {tail:.5g}, "
          f"D {div:.10g}, endpoint response {gain:.12g} bits")
    return [radius,n,tail,div,-gain,0.,gain,.5-gain]


if __name__=="__main__":
    flags()
    for n in range(1,100,2):
        direct=sum(comb(n,i)*abs(n-2*i) for i in range(n+1))/2**n
        assert abs(mean_abs(n)-direct)<1e-12
    with (HERE/"native.csv").open("w",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow("radius sign_copies unresolved D_bits negative_bits zero_bits positive_bits error_bits".split())
        for b in range(6):
            writer.writerow([f"{x:.14g}" for x in stage(2**b)])
