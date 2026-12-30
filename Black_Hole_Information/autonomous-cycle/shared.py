"""Conventions for one bright and three dark directions, in each of twenty lists."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'pointer-algebra'))
from blocks import words, ports, write

if not __debug__:
    raise SystemExit('Enable Python assertions.')

omega=np.log(21/20)
kron=np.kron
bright=np.ones((4,4))/4
dark=np.eye(4)-bright

def logical(angle):
    return dark+np.exp(1j*angle)*bright

def fmt(x):
    return f'{x:.11g}'

def gates(phi=0.,backwards=False):
    # Port, one memory bit, physical two-level flag. X maps lower to exp(i phi) upper.
    f=np.diag([1,np.exp(1j*phi)])
    flip=f@np.array([[0,1],[1,0]])@f.conj().T
    trans=kron(np.eye(2),f)
    swap=trans@np.eye(4)[[0,2,1,3]]@trans.conj().T
    S=kron(np.eye(4),swap)
    Pi=dark if backwards else bright
    W=kron(np.eye(4)-Pi,np.eye(4))+kron(Pi,kron(np.eye(2),flip))
    F=kron(np.eye(8),np.diag([1,np.exp(1j*np.pi/4)]))
    for U in (W,S):
        assert np.linalg.norm(U@U-np.eye(16))<1e-13
    return S,W,F
