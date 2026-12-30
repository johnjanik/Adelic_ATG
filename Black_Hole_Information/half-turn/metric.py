"""Preservation of the compressed quadratic form, with only the ready column specified."""
from itertools import combinations
import numpy as np
from corner import bases, matrices, power
from ports import write


def check():
    A,C,d,same = bases()
    ready = np.eye(80)[:,::4]
    I = np.eye(80)
    all_pairs = list(combinations(range(20),2))
    rows = []
    count = 0
    for x in (.001,.01,.2,.7):
        omega = np.log1p(4*x/(1-x))
        f = 1+9*x+9*x*x+x**3
        for kind in ('full','partial','pivot','words','lists','trace'):
            T,L = matrices(x,kind)
            R = 80*ready.T@T@ready
            N = 80*T-I
            F = f*(1+3*x)-1
            assert np.linalg.norm(N,2) <= F+1.e-12
            for phase in (.25,.5,1.,1.5):
                t = phase*np.pi/omega
                Q = power(L,t)
                V = power(T,t)
                G = V@Q.conj().T@ready
                for B in [V@ready,G]:
                    assert np.linalg.norm(80*B.conj().T@T@B-R,2) < 3.e-10
                    count += 1
            # All pairs tested simultaneously via the two-point witness on the ideal column.
            H = np.kron(np.eye(20),np.eye(4)-np.ones((4,4))/2)@ready
            D = H.T@N@H-R+np.eye(20)
            f0 = 0.
            for i,j in all_pairs:
                r = R[i,j]
                k = len(set(C[i])&set(C[j]))
                value = r*(D[i,i]+D[j,j])-2*D[i,j]
                assert abs(value-r*(1-x)*(4-k)/2) < 1.e-13
                assert value <= 2*np.linalg.norm(D,2)+1.e-12
                f0 = max(f0,r*(1-x)*(4-k)/(8*F))
            assert (f0>0) == (kind in ('full','partial','pivot'))
            rows.append([x,kind,format(f0,'.10g')])
    write('metric','x partition operator_bound',rows)
    print(count,'compressions verified for the joint and relative modular unitaries.')
    print('All two-word tests passed. Only the initialized column is constrained.')


if __name__ == '__main__':
    check()
