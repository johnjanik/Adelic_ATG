"""Shared coordinates for the six-site arithmetic sign tests."""
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

# Keep the exact word, port and subgroup conventions of the preceding study.
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pointer-algebra'))
from blocks import codes, good, groups, labels, partition, ports, space, words, write
from motion import arrays, D, overlap, same, turn

n=80
I=np.eye(n)
all_signs=np.array([[(-1)**(a>>j&1) for a in words] for j in range(6)])
mix=all_signs.T@all_signs/6
assert np.allclose(mix,1-2*D/3)
def bits(r):
    return np.array([[(-1)**(a>>j&1) for a in codes(r)] for j in range(r)])

def extend(A):
    return np.kron(A,np.ones((4,4)))

def matrix_log(A):
    v,U=np.linalg.eigh(A)
    assert min(v)>0
    return (U*np.log(v))@U.conj().T

def pairs():
    for r in (4,5):
        for H in groups(r):
            yield r,H,partition(codes(r),H)

def name(r,H):
    return ' '.join(format(h,f'0{r}b') for h in sorted(H))

def coordinate(H):
    return len(H)==1<<sum(h.bit_count()==1 for h in H)

def row(r,h):
    return partition(codes(r),{0,h})

def sign_test(pi,sign):
    return all(sign[i]==sign[j] for i in range(20) for j in range(i)
               if pi[i]==pi[j] and ports[i]!=ports[j])

def address(r):
    f=codes(r)
    return np.array([[(a^b).bit_count() for b in f] for a in f])

def score(r,V,x):
    change=np.sum(extend(address(r))*abs(V)**2)/(n*r)
    return x*(1-2*change)
