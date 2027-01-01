"""Exact comparisons at fixed tensor format. All arrays store probabilities.

The encoder E sends a label to a uniform law on its own cell. The decoder D
sums within each cell. The two-leg control uses signed ATG linear maps,
not quantum or stochastic channels. All tensor witnesses use no direct sum.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import csv
import numpy as np

HERE = Path(__file__).resolve().parent
FLAGS = list(product(range(2),repeat=2))
Q = (F(1,3), F(1,3))
P = (F(1,2), F(3,4))


def law(bias):
    return np.array([(bias[0] if i else 1-bias[0])*
                     (bias[1] if j else 1-bias[1]) for i,j in FLAGS],dtype=object)


def height(t):
    maximum = 0
    for entry in t.flat:
        a = F(entry)
        d = a.denominator
        assert d & (d-1)==0
        maximum=max(maximum,d.bit_length()-1,(max(1,abs(a).__ceil__())-1).bit_length())
    return maximum


def record(cut,power):
    # Cut 0 sees both reference factors, 1 sees the second, 2 sees neither.
    lengths=[power*sum(1-b for b in flag[cut:]) for flag in FLAGS]
    d=np.eye(4,dtype=object)[:,[i for i,h in enumerate(lengths) for _ in range(2**h)]]
    e=np.array([F(1,sum(v)) for v in d],dtype=object)*d.T
    assert (d@e==np.eye(4)).all()
    return np.array(lengths,dtype=object),e,d


def common_label():
    q,p=law(Q),law(P)
    result=[]
    for power in range(3):
        enc=[record(x,power) for x in range(3)]
        for x,y,z in product(range(3),repeat=3):
            lx,ex,dx=enc[x]
            ly,ey,dy=enc[y]
            _,ez,_=enc[z]
            m=ey@dx
            assert (m@ex==ey).all()
            assert ((ez@dy)@m==ez@dx).all()
            assert (m.sum(axis=0)==1).all() and m.min()>=0
            assert height(m)<=4
        for x,y in [(0,1),(1,2),(0,2)]:
            lx,ex,dx=enc[x]
            ly,ey,dy=enc[y]
            gain=(p-q)@(ly-lx)
            target=sum(p1-q1 for p1,q1 in zip(P[x:y],Q[x:y]))
            assert gain==power*target
            result.append([power,"abc"[x]+"abc"[y],len(ex),len(ey),target,gain])
    # Each control at each cut is an exact dyadic restriction of each other.
    cache=[record(x,r) for x,r in product(range(3),repeat=2)]
    for (_,e,d),(_,f,g) in product(cache,repeat=2):
        t=f@d
        assert (t@e==f).all() and (g@t==d).all()
        assert height(t)<=4
    print("81 exact encoder transports and 81 three-cut paths verified")
    print("ab, bc, ac targets in bits",*(row[4] for row in result[3:6]))
    with (HERE/"fixed.csv").open("w",newline="") as file:
        out=csv.writer(file,lineterminator="\n")
        out.writerow("power edge source_cells target_cells L_bits F_bits".split())
        out.writerows(result)


def shared():
    # Conditional on the same flag, two sites carry identical symbols.
    u=np.array([F(1,8)]*8,dtype=object)
    v=np.array([F(x,64) for x in (32,16,8,4,1,1,1,1)],dtype=object)
    def entropy(w):
        return sum(a*(a.denominator.bit_length()-1) for a in w)
    def maps(p,q):
        a=np.eye(8,dtype=object)+(q-p)[:,None]
        b=np.diag(q/p)+np.outer(q,1-q/p)
        assert (a@np.diag(p)@b.T==np.diag(q)).all()
        for m in (a,b):
            assert (m.sum(axis=0)==1).all() and (m@p==q).all()
        return a,b
    assert (entropy(u),entropy(v))==(3,2)
    for p,q in [(u,v),(v,u)]:
        a,b=maps(p,q)
        ai,bi=maps(q,p)
        for x,y in ((a,ai),(b,bi)):
            assert (x@y==np.eye(8)).all()
            # Contracting away the second symbol commutes on the full domain.
            forget=np.kron(np.eye(8,dtype=object),np.ones((1,8),dtype=object))
            assert (forget@np.kron(x,x)==x@forget).all()
        print(f"Two shared sites {entropy(p)} -> {entropy(q)} bits, heights {height(a)}, {height(b)}")
        assert max(height(a),height(b))<=9
    # Purified dyadic amplitudes with the same number of Schmidt labels.
    a=np.array([F(1,2)]*3+[F(1,4)]*3+[F(1,8)]*4,dtype=object)
    b=np.array([F(1,2)]*2+[F(1,4)]*8,dtype=object)
    assert a@a==b@b==1 and height(a/b)==height(b/a)==1
    assert entropy(b*b)-entropy(a*a)==F(3,8)
    print("Schmidt entropy change",entropy(b*b)-entropy(a*a),"bit per slot")


def arithmetic():
    # Number of visible orbits on v_2=0,d; the seed and data both live at 2.
    rows=[]
    for d in (1,2,3):
        for h in range(d+1):
            previous=None
            for n in range(d+2,d+8):
                cells=[]
                for v in (0,d):
                    odd=range(1,1<<(n-v),2)
                    sub=1<<min(n,n-h+v)
                    count=Counter((i*(1<<v))%sub for i in odd)
                    assert set(count.values())=={1<<max(0,h-v)}
                    assert len(count)==1<<(n-1-max(h,v))
                    cells.append(len(count))
                if previous is not None:
                    assert cells==[2*c for c in previous]
                previous=cells
                rows.append([n,d,h,*cells,min(h,d),d])
    print("Arithmetic orbit levels",len(rows),"all old residues retained")
    with (HERE/"orbits.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("precision valuation_gap lag cells0 cells_d slope_in_bits full_slope".split())
        w.writerows(rows)


if __name__=="__main__":
    common_label()
    shared()
    arithmetic()
