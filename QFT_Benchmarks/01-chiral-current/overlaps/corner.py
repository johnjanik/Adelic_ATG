"""A binary flag on the actual Haar corner. Evaluate trace and state separately.

The first three bands have equal widths log(5/4) and Haar masses in
proportion 1,4/5,(4/5)^2. The remainder is split exactly in half.
The test uses the conditional mean of log h on every atom, not log of
the mean h. An atom here is a numerical integration region.
"""
import csv
import sys
from pathlib import Path
from fractions import Fraction as F
from math import log
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"entropy"))
from arithmetic_check import shells

Z,V,MEAN=shells(100)
W=log(5/4)
GAMMA=W**2/(9*Z)
SHAPE=(F(4,9),-F(1),F(5,9),F(0))
assert sum(SHAPE)==sum(x*F(4,5)**i for i,x in enumerate(SHAPE))==0
assert sum(i*x for i,x in enumerate(SHAPE))==F(1,9)
assert 3*W<log(2)


def cells(coordinates):
    """One partition on which all the chosen cuts are visible."""
    psi=[W/Z]*3
    tau=[(4/5)**j/5/V for j in range(3)]
    depth=[(j+.5)*W for j in range(3)]
    psi.append(1-sum(psi))
    tau.append(1-sum(tau))
    depth.append((MEAN-np.dot(psi[:3],depth))/psi[-1])
    weights,trace,s,tags=[],[],[],[]
    for j,f in enumerate(SHAPE):
        theta=[(1-u*f)/2 for u in coordinates]
        edges=sorted(set([F(0),F(1)]+theta))
        for l,r in zip(edges,edges[1:]):
            weights.append(float(r-l)*psi[j])
            trace.append(float(r-l)*tau[j])
            s.append(depth[j])
            tags.append([int(r<=v) for v in theta])
    psi,tau,s,flags=map(np.array,(weights,trace,s,tags))
    np.testing.assert_allclose(psi@flags,.5,atol=2e-15,rtol=0.)
    np.testing.assert_allclose(tau@flags,.5,atol=2e-15,rtol=0.)
    return psi,tau,s,flags.T


def test():
    coordinates=[F(n,8) for n in range(-8,9)]
    h,tau,s,flags=cells(coordinates)
    # Each map measures the old bit then prepares a conditional reference.
    dec=[np.column_stack((1-v,v)) for v in flags]
    enc=[2*d.T*h for d in dec]
    def channel(i,j):
        return dec[i]@enc[j]

    defect=0.
    for i in range(len(flags)):
        for j in range(len(flags)):
            m=channel(i,j)
            np.testing.assert_allclose(h@m,h,atol=1.e-15)
            np.testing.assert_allclose(tau@m,h,atol=1.e-15)
            for k in range(len(flags)):
                via=m@channel(j,k)
                defect=max(defect,np.abs(via-channel(i,k)).sum(axis=1).max())
    assert defect<3e-15
    assert np.abs(h-tau).sum()>0.01
    print("Arithmetic corner   Z %.12f   gamma %.12f" % (Z,GAMMA))
    print(f"17 cuts, 4913 compositions. Largest row L1 error {defect:.3g}")
    rows=[]
    for p in (.2,.5,.8):
        d=p*log(2*p)+(1-p)*log(2*(1-p))
        ref=-log(V/Z)-MEAN
        previous=None
        for i,u in enumerate(coordinates):
            mass=np.array([1-p,p])@enc[i]
            mult=mass/h
            entropy=-mass@(np.log(mult)+log(V/Z)+s)
            divergence=mass@np.log(mult)
            target=-d+float(u)*(2*p-1)*GAMMA
            np.testing.assert_allclose([entropy-ref,divergence],[target,d],
                                       atol=1.e-15,rtol=0.)
            if previous is not None:
                np.testing.assert_allclose(.5*np.abs(mass-previous).sum(),
                                           abs(2*p-1)*W/(8*Z),atol=1e-15)
            previous=mass
            rows.append([p,float(u),tau@flags[i],h@flags[i],mass@s,entropy-ref,d,target])
    print("p=.8, response from u=0 to u=1: %.12f nats" % (.6*GAMMA))
    return rows


def costs():
    """Necessary copy count for first-order exactness, D_branch = 2 L."""
    c=log(2)/2
    assert 2*np.exp(c)/log(2)/(np.exp(log(2)-c)-1)<10
    data=[]
    for j in range(0,21):
        ell=2.**j
        cap=log((2*ell+log(10))/c)
        data.append([ell,2*ell,cap,ell/cap,int(np.ceil(ell/cap))])
    for row in data[::5]:
        print(f"L={row[0]:.0f} nats requires at least {row[-1]} input copies")
    return data


if __name__=="__main__":
    assert np.max(np.abs(np.array(shells(60))-np.array(shells(100))))<1.e-13
    for file,header,rows in [
            ("corner.csv","p u trace_flag psi_flag depth excess D predicted_excess",test()),
            ("cost.csv","L D_branch capacity_per_copy lower_bound minimum_integer",costs())]:
        with (HERE/file).open("w",newline="") as stream:
            w=csv.writer(stream,lineterminator="\n")
            w.writerow(header.split())
            w.writerows([f"{x:.13g}" for x in row] for row in rows)
