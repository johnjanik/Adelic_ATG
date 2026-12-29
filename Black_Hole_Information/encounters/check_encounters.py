"""Repeated contacts and passive comparisons. Run with assertions enabled.

The numerical tests concern finite formulas, not convergence in the net.
All simulated velocity weights and the toy spectrum are explicitly specified.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, exp, lcm, log, log1p, sqrt

import numpy as np


def save(name, headers, rows):
    with open(name+'.csv','w',newline='') as fp:
        w = csv.writer(fp,lineterminator='\n')
        w.writerow(headers.split())
        w.writerows(rows)


def arithmetic():
    # Enclose the logarithms and the shell volumes with rational arithmetic.
    V = Q()
    Z = [Q(),Q()]
    F = [Q(),Q()]
    L = 1
    for j in range(1,81):
        L = lcm(L,j)
        V += Q(1,L*j*(j+1))
        x = Q(1,2*j+1)
        lo = sum(2*x**k/k for k in range(1,51,2))
        hi = lo+2*x**51/(51*(1-x*x))
        if j == 2:
            A = [lo/2,hi/2]
        for i,y in enumerate([lo,hi]):
            Z[i] += y/L
            if 4<=j<=8:
                F[i] += y/L
    tail = Q(1,2**79)
    Z[1] += tail
    lower = A[0]/Z[1], 1/(12*(V+tail)), F[0]/Z[1]
    upper = A[1]/Z[0], 1/(12*V), F[1]/Z[0]
    zl,zu = Q('.23864593'),Q('.23864594')
    assert zl*(1-zl)**2 < lower[1] < upper[1] < zu*(1-zu)**2
    p,h,f = lower
    db = p*h*f/4
    du = upper[0]*upper[1]*upper[2]/4
    assert Q('.0001843067') < db < du < Q('.0001843068')
    for r,bound in [(Q('.475'),Q('.0000174')),(Q('.95'),Q('.000147'))]:
        assert db*r*r/(1+(1-r*r)*zu/(1-zu))**4>bound
    p,h,f = map(float,lower)
    z = .24
    for _ in range(6):
        z -= (z*(1-z)**2-h)/((1-z)*(1-3*z))
    return p,h,f,z


p,h,f,z = arithmetic()
N = z/(1-z)
a,b = p*f/4,p*f/2
d = a+b
delta = h*(b-a)
theta = 1.5*delta
gamma = [2*h*((1-z)*d+(1/z-z)*s) for s in (b,a)]


def signal(r):
    return delta*r*r/(1+(1-r*r)*N)**4


def limit(t):
    return N*exp(-gamma[0]*t)+(1-N)*exp(-gamma[1]*t)


def constants():
    left,right = 0,1000
    for _ in range(60):
        t = (left+right)/2
        if limit(t)>.5:
            left=t
        else:
            right=t
    assert 256.775 < t < 256.777
    print(f'delta {delta:.12g}, theta {theta:.12g}, d {d:.12g}')
    print(f'z {z:.12g}, N {N:.12g}, gamma {gamma[0]:.11g}, {gamma[1]:.11g}')
    print(f'Half contrast at one location {log(.5)/log1p(-d):.8f} contacts.')
    print(f'Weak-overlap scaled half contrast {t:.8f}.')
    print(f'Limiting cell contrasts at mass .95, two arms {signal(.475):.10g}, one {signal(.95):.10g}.')
    # Verify fresh triple control by explicit partial trace in 27 labels.
    u = np.eye(27)
    u[[0,13]] = u[[13,0]]
    ref = np.kron(np.kron([p,p/2,1-1.5*p],[h,h,1-2*h]),[f/4,f,1-1.25*f])
    assert np.allclose(u@u,np.eye(27))
    assert abs(np.dot(np.diag(u),ref)-(1-2*theta)) < 1.e-14
    X = np.array([[0.,1.],[1.,0.]])
    W = np.kron((np.eye(2)+X)/2,np.eye(27))+np.kron((np.eye(2)-X)/2,u)
    for i,j in product(range(2),repeat=2):
        A = np.zeros((2,2))
        A[i,j] = 1
        got = (W@np.kron(A,np.diag(ref))@W.T).reshape(2,27,2,27).trace(axis1=1,axis2=3)
        assert np.max(abs(got-((1-theta)*A+theta*X@A@X)))<1.e-14


def emission(q,L):
    # Number coefficients of a thermal state and its derivative at (1-q)N.
    y = (1-q)*N
    m = np.arange(L)
    law = y**m/(1+y)**(m+1)
    slope = (np.r_[0.,m[1:]*y**(m[1:]-1)]/(1+y)**(m+1)
             -(m+1)*law/(1+y))
    # Divide the signed input by q to avoid cancellation.
    return np.kron(law,slope)-np.kron(slope,law)


def observation(q,L):
    # Analytical coefficient extraction from the two series on p. 9.
    D = 1+(1-q)*N
    x = 1-q/D
    m = np.arange(L)
    zero = x**m/D
    one = zero-(m+1)*x**m/D**2+np.r_[0.,m[1:]*x**(m[1:]-1)]/D**2
    return np.kron(zero,one)


@lru_cache(None)
def amplitudes(t,q):
    # Rows are probabilities for b occupation 0 or 1, columns d input 0..t.
    zero = np.array([comb(t,i)*(1-q)**i*q**(t-i) for i in range(t+1)])
    if t==0:
        return np.array([[1.],[0.]])
    if q==1:
        one = np.zeros_like(zero)
        one[1] = 1.
    else:
        one = zero*((1-q)*t-np.arange(t+1))**2/(t*q*(1-q))
    assert abs(zero.sum()-1)<1.e-12 and abs(one.sum()-1)<1.e-12
    return np.stack([zero,one])


def transition(q,L,bath):
    # Tensor factors of the squared amplitudes of rotated |i><j|.
    # Return indices are m (input), k (output). Paths leaving [0,L)^2
    # and paths with a changed-branch bath occupation > bath are discarded.
    J = np.zeros((2,2,L,L))
    active = np.zeros((2,L))
    for m in range(L):
        for u in range(bath+1):
            t = m+u
            start = (1-z)*z**u*amplitudes(t,q)[:,m]
            active[:,m] += start
            for i,j in product(range(2),repeat=2):
                end = t+i-j
                if end>=0:
                    last = min(end+1,L)
                    J[i,j,m,:last] += start[j]*amplitudes(end,q)[i,:last]
    K = np.eye(L*L)*(1-d+d*(1-z**(bath+1))**2)
    for s,weight in enumerate((a,b)):
        stay = np.kron(J[s,s],J[1-s,1-s])
        change = np.kron(J[1-s,s],J[s,1-s])
        interference = np.kron(active[s],active[1-s])
        K += weight*(stay+change-2*np.diag(interference))
    assert np.min(K)>=-1.e-15 and np.max(K.sum(1))<1+2.e-14
    assert np.max(abs(np.kron(active[0],active[1])-observation(q,L)))<1.e-13
    return K


def powers(K,ns,x):
    matrices = []
    for _ in range(max(ns).bit_length()):
        matrices.append(K)
        K = K@K
    for n in ns:
        y = x.copy()
        for i,A in enumerate(matrices):
            if (n>>i)&1:
                y = y@A
        yield y


def contact_scan(L,bath):
    rows = []
    for q in (1.,.95,.5,.1,.01,.00175,.00025):
        ts = list(range(0,1001,20))+[257]
        ns = sorted(set(round(t/q) for t in ts))
        K = transition(q,L,bath)
        x = emission(q,L)
        # The exact signed law has zero mass. Center before truncation to
        # avoid amplifying the constant part of the effect at small q.
        y = observation(q,L)-h
        u = (1-q)*N
        ratio = u/(1+u)
        tail = 2*(2*ratio**L+L*ratio**(L-1))/(1+u)**2
        for n,(state,surv) in zip(ns,powers(K,ns,np.stack([x,abs(x)]))):
            normalized = float(state @ y)*delta*q/signal(q)
            lost = (tail+max(0.,abs(x).sum()-surv.sum()))*delta*q/signal(q)
            if q==1:
                assert abs(normalized-(1-d)**n)<1.e-10
            if n==0:
                assert abs(normalized-1)<2.e-9
            rows.append([q,n,n*q,normalized,limit(n*q),lost])
    return rows


def contacts():
    fine,small = contact_scan(24,32),contact_scan(20,32)
    assert len(fine)==364 and len(fine)==len(small)
    rows = [x+[abs(x[3]-y[3])] for x,y in zip(fine,small)]
    assert max(r[-1] for r in rows)<1.e-8
    assert max(r[5] for r in rows)<2.e-6
    assert max(abs(r[3]-r[4]) for r in rows if r[0]==.00025)<5.e-5
    print('364 contact diagnostics, cutoffs 20 and 24 agree within 1e-8.')
    for q,n,s,est,asym,loss,diff in rows:
        if abs(s-257)<.51:
            print(f'q {q:g}, n {n}, contrast fraction {est:.6f}, scaling law {asym:.6f}')
    save('contacts','mass contacts scaled_count contrast_fraction weak_limit '
         'loss_diagnostic cutoff_difference',rows)
    return rows


def moments():
    # Toy model. Bulk translation removed. The three atoms per arm are
    # assigned masses .96, .02, .02. The two phases need only avoid aliasing.
    lam = np.array([0.,1.,-1.])
    xi = np.sqrt([.96,.02,.02])
    x = np.r_[xi, np.zeros(3)]
    y = np.r_[np.zeros(3), xi]
    eta = (x-y)/sqrt(2.)
    S = np.eye(6)-2*np.outer(eta,eta)
    assert np.max(abs(S@x-y))<1.e-14
    shapes,vals = [],[]
    for beta in (1.,.5):
        v = np.r_[lam,beta*lam]
        dark = np.zeros((6,6))
        for speed in np.unique(v):
            P = np.diag((v==speed).astype(float))
            proj = P@eta
            D = P-np.outer(proj,proj)/(proj@proj)
            dark += D
            vals.append([beta,speed,x@D@x,x@D@y])
        assert np.max(abs(dark@dark-dark))<1.e-14
        assert abs(x@dark@x-(.5 if beta==1 else .48))<1.e-13
        U,L = [np.diag(np.exp(1j*phase*v)) for phase in (1.,sqrt(2.))]
        for prob in (theta,.5):
            B = np.kron(U,L.conj())
            C = ((1-prob)*np.eye(36)+prob*np.kron(S,S))@B
            # The same branch is used in both legs. Check by enumeration.
            v0 = np.kron(x,x)
            for n in range(1,9):
                sample = 0j
                for history in product([0,1],repeat=n):
                    z1 = z2 = x
                    for s in history:
                        z1,z2 = U@z1,L@z2
                        if s:
                            z1,z2 = S@z1,S@z2
                    pseq = prob**sum(history)*(1-prob)**(n-sum(history))
                    sample += pseq*(x@z1)*(x@z2).conjugate()
                assert abs(v0@np.linalg.matrix_power(C,n)@v0-sample)<2.e-13
            # Dark comparison is exact at both momenta. Remove it at input.
            off = x-dark@x
            pair = np.kron(off,off)
            q = C
            for k in range(25):
                n = 2**k
                value = v0@q@pair
                assert abs(value)<1+1.e-7
                shapes.append([beta,prob,n,value.real,value.imag,abs(value)])
                q = q@q
            assert abs(value)<1.e-7
    print('Checked 2,040 complete histories in 32 coupled second-moment comparisons.')
    save('histories','relative_scale probability layers real imaginary absolute',shapes)
    save('shared','relative_scale excess_in_toy_units same_arm cross_arm',vals)
    return shapes,vals


def controls():
    rows=[]
    for i in range(95,101):
        w = i/100
        rows.append([w,signal(w/2),signal(w),signal(0)])
    save('controls','mass comparison differential original_reflection',rows)
    return rows


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args = parser.parse_args()
    constants()
    run = contacts()
    hist,projections = moments()
    tests = controls()
    if args.plot:
        from figures import draw
        draw(run,hist,projections,tests)
    print('Verified finite calculations. The limits require the proofs.')
