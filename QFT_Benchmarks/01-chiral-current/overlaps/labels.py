"""Exact rank checks and a one-copy alternative to measuring every cut."""
from itertools import combinations
import csv

import numpy as np
import sympy as sp
from scipy.special import entr
from triple import HERE, reference, probabilities, data, EDGES, COUNTS


def rank_check(n):
    width=2**n
    constraints=[]
    for x,y in combinations(range(n),2):
        for z in set(range(n))-{x,y}:
            for a in range(width):
                if (a>>z)&1:
                    continue
                b=a+2**z
                constraints.append({width*x+a:1,width*y+a:-1,
                                    width*x+b:-1,width*y+b:1})
    # Columns are a free common function and one free unary function per cut.
    cols=width+2*n
    basis={(x*width+a,j):1 for x in range(n) for a in range(width)
           for j in (a,width+2*x+((a>>x)&1))}
    U=sp.SparseMatrix(width*n, cols, basis)
    A=sp.SparseMatrix(len(constraints),width*n,
                      {(i,j):v for i,row in enumerate(constraints) for j,v in row.items()})
    assert (A*U).is_zero_matrix
    rank=A.rank()
    dim=A.cols-rank
    unary=U.rank()
    assert unary==cols-1
    assert dim-unary==(1 if n==2 else 0)
    return n,A.cols,A.rows,rank,dim,unary


def record(p,x):
    # J uniform, only the selected cut is measured on this input.
    return [np.full(m, p[j,i]/(3*m)) for j in range(3) for i in range(2)
            for m in [int(COUNTS[j,i])**3 if x==j else 1]]


def check():
    sigma=reference()
    obs,k=data(sigma)
    vac=probabilities(sigma,obs)
    rng=np.random.default_rng(47)
    worst=0.
    gap=0.
    for trial in range(12):
        a=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
        r=a@a.conj().T
        r=r/np.trace(r)
        p=probabilities(r,obs)
        measured=[]
        for x in range(3):
            u,v=record(p,x),record(vac,x)
            np.testing.assert_allclose([f.sum() for f in u],p.flatten()/3,atol=3e-15)
            measured.append(entr(np.concatenate(u)).sum()-entr(np.concatenate(v)).sum())
        for x,y in EDGES:
            target=np.trace((r-sigma)@(k[x]-k[y])).real
            worst=max(worst,abs(measured[y]-measured[x]-target))
        # The entropy Hessian along a line is the same for all cut outputs.
        line=[]
        for x in range(3):
            u=np.concatenate(record(p,x))
            v=np.concatenate(record(vac,x))
            line.append(np.sum((u-v)**2/((u+v)/2)))
        gap=max(gap,np.ptp(line))
    assert worst<2.e-14 and gap<1e-14
    print("Single-copy randomized cut response error %.3g, Hessian spread %.3g" %
          (worst,gap))
    # Rotate just the global reference by the embedded second-cut clock.
    h,u=np.linalg.eigh(k[1])
    rot=(u*np.exp(1j*h))@u.T.conj()
    state=rot@sigma@rot.T.conj()
    susceptibility=np.trace((state-sigma)@(k[0]-k[1])).real
    assert susceptibility>.001
    print("Global reference orbit, ab response at time one %.12g" % susceptibility)


if __name__=="__main__":
    with (HERE/"ranks.csv").open("w",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow("cuts variables comparisons rank allowed common_plus_unary".split())
        for n in range(2,6):
            row=rank_check(n)
            print("Cuts %d, solutions of dimension %d, common plus unary %d" %
                  (n,row[-2],row[-1]))
            w.writerow(row)
    check()
