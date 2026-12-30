"""Exact block identities, static parity obstruction and a forward-only contact."""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions.')
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'coherent-loading'))
from register import words, ports, S, I, Z, J, fmt, write, target

E=np.eye(2)
P=np.diag([1.,0.])
Q=E-P
pivot=np.diag([1.,0.,0.,0.])
eye=np.eye(6)
K=np.kron


def expi(H,a):
    e,v=np.linalg.eigh(H)
    return (v*np.exp(1j*a*e))@v.conj().T


def err(X):
    return np.linalg.norm(X,ord=2)


def flag(phi):
    z=np.exp(1j*phi)
    return np.array([[0,z.conjugate()],[z,0]])


def controlled(n,X):
    return K(np.eye(len(n))-n,E)+K(n,X)


def contact(X):
    # Two unconditional forward pulses of strength pi/(4 lambda).
    D=np.eye(8)-2*K(I-pivot,Q)
    half=K(I,(E+1j*X)/np.sqrt(2))
    phase=K(I, E)-K((1+1j)*pivot, E)
    return phase@half@D@half@D


def parity():
    # Modulo eight, odd squares are one. The two required products differ by four.
    odds=range(1,8,2)
    residues={(z*z%8,(-3*u*u)%8) for z in odds for u in odds}
    assert residues=={(1,5)}
    for j,k in combinations(range(6),2):
        assert any((j in C)!=(k in C) for C in ports)
    print('All 15 pointer exchanges have forbidden witnesses. Static residues',sorted(residues))


def matrices(word,C):
    a=[int(word>>j&1) for j in range(6)]
    sign=1-2*a[0]
    outside=[j for j in range(6) if j not in C]
    # L is the sign times the all-ones matrix on the list, with no leakage.
    L=sign*np.eye(6,dtype=int)
    T=np.zeros_like(L)
    for k in range(1,6):
        T[k,0]=a[k]-a[0]
        T[0,k]=-T[k,0]
        L[k,0]=L[0,k]=T[k,0]
        for j in range(1,k):
            L[j,k]=L[k,j]=a[j]+a[k]-1
    for H in [L,T]:
        assert not H[np.ix_(outside,C)].any()
    assert np.array_equal(L[np.ix_(C,C)],sign*J)
    D=np.diag([1]+[sign]*5)
    B=D@T@D
    rot=expi(-1j*B,np.pi/(3*np.sqrt(3)))
    R=rot[np.ix_(C,C)]
    assert np.max(np.abs(R[:,0]-.5))<1e-14
    return L[np.ix_(C,C)],R


def main():
    parity()
    checks=[]
    for word,C in zip(words,ports):
        L,R=matrices(word,C)
        for phi in (0.,-1.37,2.09):
            X=flag(phi)
            W=controlled(S,X)
            static=expi(K(L/4,(E-X)/2),-np.pi)
            run=K(R,E)@contact(X)@K(R.conj().T,E)
            checks.append([format(word,'06b'),phi,fmt(err(static-W)),fmt(err(run-W)),fmt(err(run@run-np.eye(8)))])
            assert max(float(x) for x in checks[-1][2:])<1e-13
    write('locality','word phase static_error switched_error inverse_error',checks)
    print('Static four-triple sums and switched three-triple sums passed on all 20 words and three phases.')
    print('Worst operator error below 1e-13, including the inverse on the whole pair.')


if __name__=='__main__':
    main()
