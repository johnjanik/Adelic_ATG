"""Exact diamond error for every list-dependent real hit sign.
Certificates use the nearest point to the origin in a convex hull.
"""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import sympy as sp
from encoder import labels, write


def orbit(signs):
    ans=set()
    for pi in permutations(range(1,6)):
        index=[labels.index(tuple(sorted(pi[i-1] for i in S))) for S in labels]
        ans.update(tuple(a*signs[k] for k in index) for a in (1,-1))
    return ans


def certificate(V):
    # The optimizer in R^5 is a mixture of at most six affinely independent rows.
    for n in range(1,7):
        for a in combinations(range(V.rows),n):
            B=V[list(a),:]
            K=(B*B.T).row_join(-sp.ones(n,1)).col_join(sp.ones(1,n).row_join(sp.zeros(1,1)))
            try:
                sol=K.inv()*sp.eye(n+1)[:,n]
            except sp.matrices.exceptions.NonInvertibleMatrixError:
                continue
            t=sol[:n,:]
            if min(t)<=0:
                continue
            w=B.T*t
            h=w.dot(w)
            if min(V*w)>=h:
                p=sp.zeros(V.rows,1)
                for k,j in enumerate(a):
                    p[j]=t[k]
                return p
    raise AssertionError('No valid certificate')


def main():
    todo=set(product([-1,1],repeat=10))
    rows=[]
    total=Counter()
    fidelity=Counter()
    while todo:
        signs=min(todo)
        same=orbit(signs)
        assert same<=todo
        todo-=same
        V=sp.Matrix([[s*int(j in S) for j in range(1,6)] for s,S in zip(signs,labels)])
        p=certificate(V)
        w=V.T*p
        h=w.dot(w)
        assert min(p)>=0 and sum(p)==1 and min(V*w)==h
        err=F(3-h,4)
        G=(sp.ones(10)+V*V.T)/4
        assert 1-(p.T*G*p)[0]==err
        assert min(G*p)==1-err
        # Verify the witness without any floating-point eigenvalue calculation.
        assert sp.diag(*p)*((sp.ones(10)-G)*p-err*sp.ones(10,1))==sp.zeros(10,1)
        c=F(sum(G),100)
        fidelity[c]+=len(same)
        total[err]+=len(same)
        rows.append([''.join('+' if s>0 else '-' for s in signs),len(same),c,err,h,*list(p)])
    with open('phases.csv') as f:
        expected={F(r['fidelity']):int(r['sign_assignments']) for r in csv.DictReader(f)}
    assert dict(fidelity)==expected
    assert sum(total.values())==1024 and total[F(3,10)]==2
    assert sorted(total)[1]==F(39,58) and total[F(39,58)]==10
    assert max(total)==F(3,4) and total[F(3,4)]==692
    write('angles','signs multiplicity fidelity error norm_squared '+' '.join('p'+''.join(map(str,S)) for S in labels),sorted(rows,key=lambda r:r[3]))
    print('Signed triples up to relabeling and global sign:',len(rows))
    for error in sorted(total):
        print(error,total[error])


if __name__=='__main__':
    main()
