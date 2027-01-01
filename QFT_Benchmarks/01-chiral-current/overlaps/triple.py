"""Three nested matrix cuts with noncommuting reference logarithms.

All logarithms are natural. One joint record carries three spectral labels
and a common Haar residue. Output entropies are summed over actual cells.
"""
from itertools import product, combinations
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, logm
from scipy.special import entr

HERE = Path(__file__).resolve().parent
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
THETA = np.arccos(2/3)
SIGNS = (1, -1)
BITS = list(product((0,1), repeat=3))
EDGES = list(combinations(range(3), 2))
NAMES = "abc"
COUNTS = np.array([[2, 1], [11, 7], [31, 23]])
DENOM = np.array([12,36,54])


def axis(t):
    return np.cos(t)*Z+np.sin(t)*X


def reference():
    return block_diag(*[(np.eye(2)+axis((s+t)*THETA)/3)/8
                        for s,t in product(SIGNS, repeat=2)])


def reduce_to(a, x):
    return a.reshape(2**x,8 >> x,2**x,8 >> x).trace(axis1=0,axis2=2)


def data(sigma):
    obs, k = [], []
    for x in range(3):
        local = reduce_to(sigma,x)
        w,v = np.linalg.eigh(local)
        counts = np.rint(w*DENOM[x]).astype(int)
        np.testing.assert_allclose(w,counts/DENOM[x],atol=1e-15,rtol=0.)
        assert set(counts)==set(COUNTS[x])
        obs.append([np.kron(np.eye(2**x), v[:,counts==m]@v[:,counts==m].T)
                    for m in COUNTS[x]])
        k.append(-np.kron(np.eye(2**x),logm(local)).real)
    return np.array(obs),np.array(k)


def probabilities(rho, obs):
    p = np.einsum("ij,xyji->xy",rho,obs).real
    np.testing.assert_allclose(p.sum(axis=1), 1., atol=1e-14)
    return p


def outputs(p, power):
    joint = np.array([np.prod(p[range(3),a]) for a in BITS])
    records = []
    for x in range(3):
        m = np.array([int(COUNTS[x,a[x]])**power for a in BITS])
        table = np.zeros((8,max(m)))
        for j,size in enumerate(m):
            table[j,:size] = joint[j]/size
        np.testing.assert_allclose(table.sum(axis=1), joint, atol=1e-15)
        records.append(table)
    return records


def forward(table, dest):
    # Read the complete flag, replace its conditional uniform cell.
    weight = dest.sum(axis=1,keepdims=True)
    return table.sum(axis=1,keepdims=True)*(dest/weight)


def check_clock(records):
    worst = 0.
    for x,y in EDGES:
        for a,alpha in enumerate(BITS):
            if alpha[3-x-y]:  # Third coordinate labels the two matrix units.
                continue
            b = a + 2**(2-(3-x-y))
            gaps = [np.log(records[z][a,0]/records[z][b,0]) for z in (x,y)]
            worst = max(worst, abs(gaps[0]-gaps[1]))
    return worst


def main():
    sigma = reference()
    obs,k = data(sigma)
    q = probabilities(sigma,obs)
    gap = [np.linalg.norm(k[x]@k[y]-k[y]@k[x]) for x,y in EDGES]
    overlaps = [np.trace(P@Q) for x,y in EDGES for P,Q in product(obs[x],obs[y])]
    assert min(gap)>1e-3 and min(overlaps)>0
    print("Commutator norms ab, ac, bc",*(f"{g:.9f}" for g in gap))
    print("Smallest cross-cut projection overlap %.9f" % min(overlaps))
    perturb = np.kron(Z,np.kron(np.eye(2),X))/8
    assert np.all(reduce_to(perturb,1)==0)
    rows,err,loop,clock,path = [],0.,0.,0.,0.
    rng=np.random.default_rng(253)
    draws=[]
    for _ in range(100):
        v=rng.standard_normal((8,8))+1j*rng.standard_normal((8,8))
        r=v@v.conj().T
        draws.append((None,r/np.trace(r)))
    for t,rho in [(t,sigma+t*perturb) for t in (-.4,-.1,-.001,0.,.001,.1,.4)]+draws:
        assert np.linalg.eigvalsh(rho).min()>0
        p=probabilities(rho,obs)
        target=np.einsum("ij,xji->x",rho-sigma,k).real
        if t is not None:
            ds=[entr(np.linalg.eigvalsh(reduce_to(rho,x))).sum()-
                entr(np.linalg.eigvalsh(reduce_to(sigma,x))).sum() for x in range(3)]
        for power in (0,1,2):
            vac = outputs(q,power)
            signal = outputs(p,power)
            delta = np.array([entr(s).sum()-entr(v).sum() for s,v in zip(signal,vac)])
            clock=max(clock,check_clock(vac),check_clock(signal))
            # Intermediate and final states agree pointwise for all paths.
            for x,y,z in ((0,1,2),(2,1,0),(1,0,2),(0,2,1)):
                mid=forward(signal[x],vac[y])
                end=forward(mid,vac[z])
                path=max(path,np.abs(mid-signal[y]).sum(),np.abs(end-signal[z]).sum(),
                         np.abs(end-forward(signal[x],vac[z])).sum())
            increment=[]
            for x,y in EDGES:
                L=target[x]-target[y]
                F=delta[y]-delta[x]
                increment.append(F)
                err=max(err, abs(F-power*L))
                if t is not None:
                    rows.append((t,power,NAMES[x]+NAMES[y],L,F,ds[y]-ds[x]+F))
            loop=max(loop,abs(increment[0]+increment[2]-increment[1]))
    assert max(err,loop,clock,path)<2e-14
    assert all(row[-1]>-1e-13 for row in rows if row[1]==1)
    assert all(min(r[-1] for r in rows if r[1]==k0)<-1e-3 for k0 in (0,2))
    print(f"107 inputs, maximum errors in response {err:.3g}, telescope {loop:.3g}, "
          f"clock gaps {clock:.3g}, full state L1 {path:.3g}")
    with (HERE/"triple.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("t power edge target response corrected_gain".split())
        for t,powr,edge,*vals in rows:
            w.writerow([t,powr,edge]+[f"{v:.13g}" for v in vals])


if __name__=="__main__":
    main()
