"""Reuse the balanced words, physical ports and binary subgroups of the pointer study."""
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit("These checks require Python assertions.")

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pointer-algebra'))
from blocks import words,ports,groups,codes,good,partition,write
from motion import power,arrays,overlap,D as distance

n=len(words)*4
V=np.kron(np.eye(len(words)),np.full((4,1),.5))
Pi=V@V.T
one=np.eye(n)
missing=4-overlap

def cases():
    for r in (4,5):
        for H in groups(r):
            label=' '.join(format(h,f'0{r}b') for h in sorted(H))
            yield r,H,label,partition(codes(r),H)

def logarithm(a):
    v,u=np.linalg.eigh(a)
    assert min(v)>0
    return (u*np.log(v))@u.conj().T

def states(x,partition):
    P,Q=arrays(x,partition)
    return P/n,Q/n

def binary(x):
    a,c=1+3*x,1-x
    return (a*np.log(a)+3*c*np.log(c))/4

def fmt(a):
    return f'{a:.11g}'
