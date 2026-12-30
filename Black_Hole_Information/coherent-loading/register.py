"""Shared coordinates of the twenty-word, eighty-port loading experiment."""
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pointer-algebra'))
from blocks import ports, words, write

J=np.ones((4,4),int)
I=np.eye(4,dtype=int)
S=J/4
Z=np.diag([1,-1,-1,-1])
twice=2*I-Z@J@Z
H=twice/2
n=80
PI=np.kron(np.eye(20),S)

def target(t):
    return I+np.expm1(1j*t)*S

def fmt(x):
    return f'{x:.11g}'
