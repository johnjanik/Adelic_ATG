"""Finite checks for conserved currents. Run in a writable copy with assertions on."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, gcd, lcm, log, log1p

import numpy as np


# Integer volume and logarithm enclosures adapted from the continuous study.
def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


J=48
S=10**20
D=10**14
L=[1]
for i in range(1,J+2):
    L.append(lcm(i,L[-1]))


def up(a,b):
    return (a+b-1)//b


def volume(a,b):
    """Enclose the raw tracial source volume of a/b in units of 1/S."""
    lo=hi=0
    for j in range(a//b,J+1):
        for k in range(max(1,j*b//a),((j+1)*b-1)//a+1):
            l=max(j*b,k*a)
            h=min((j+1)*b,(k+1)*a)
            if l>=h:
                continue
            div=lcm(L[j],b*(L[k]//gcd(a,L[k])))
            n,d=(h-l)*b*S,h*l*div
            lo+=n//d
            hi+=up(n,d)
    return lo,hi+up(S,(J+1)*L[J+1])


V0,V1=volume(1,1)


@lru_cache(None)
def weight(a,b):
    x,y=volume(a,b)
    u,v=volume(a*a,b*b)
    # w=2 lambda
    return 2*x*x*u*D//V1**3,up(2*y*y*v*D,V0**3)


@lru_cache(None)
def logbox(l,h):
    # log(h/l) = 2 atanh((h-l)/(h+l)), with ratio at most 1/3
    assert 0<l<=h<=2*l
    x,y=h-l,h+l
    a,b=x,y
    t=0
    for k in range(1,48,2):
        t+=2*S*a//(k*b)
        a*=x*x
        b*=y*y
    assert 18*S < 8*49*3**49
    return t,t+25


@lru_cache(None)
def psi_raw(a,b,start=1):
    low=high=0
    for j in range(max(start,a//b),J+1):
        for k in range(max(1,j*b//a),((j+1)*b-1)//a+1):
            l=max(j*b,k*a)
            h=min((j+1)*b,(k+1)*a)
            if l>=h:
                continue
            div=lcm(L[j],b*(L[k]//gcd(a,L[k])))
            u,v=logbox(l,h)
            low+=u//div
            high+=up(v,div)
    return low,high+up(S,2**(J-1))




def bounds():
    z0,z1 = psi_raw(1,1)
    total = Q()
    tail_table = []
    for a in range(2,65):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            total += Q(psi_raw(a,b)[1]*psi_raw(a*a,b*b)[1]*volume(a,b)[1],
                       z0*z0*V0)*Q(b*(a+b),a*a)
        if a in (2,3,4,8,16,32,64):
            tail_table.append((a,float(total)))
    outside = 2*Q(psi_raw(1,1,8)[1],z0)
    c = Q(3*logbox(1,2)[1],z0)**2*Q(S,V0)
    large = c*(8+Q(64,7))/(2*64**2)
    assert total<Q('0.0302') and outside<Q('.00047') and c<Q('7.7')
    assert 1-total-outside-large>Q('.95')
    save('incident','height incident_union_upper_approx',tail_table)

    # Both roots of an isolated pair at ratio 3/2.
    l2 = Q(logbox(1,2)[0],S)
    l32 = Q(logbox(2,3)[1],S)
    l43 = Q(logbox(3,4)[0],S)
    zeta = sum(Q(1,k*k) for k in range(1,101))+Q(1,100)
    pair = (l2/3-l32/6)*l43*Q(S**3,36*V1*z1*z1)/zeta
    assert pair>Q('.001405')

    # Cell probabilities and thermal oscillator.
    def delta_at(i,V,Z):
        p = Q(logbox(2,3)[i],2*Z)
        h = Q(S,12*V)
        f = sum(Q(logbox(j,j+1)[i],Z*L[j]) for j in range(4,9))
        return p*h*f/4
    low,high = delta_at(0,V1,z1),delta_at(1,V0,z0)
    assert Q('.00018430672121')<low<high<Q('.00018430672122')
    zl,zu = Q('.23864593'),Q('.23864594')
    assert zl*(1-zl)**2 < Q(S,12*V1) < Q(S,12*V0) < zu*(1-zu)**2
    def contrast(r):
        return low*r*r/(1+(1-r*r)*zu/(1-zu))**4
    assert contrast(Q('.95'))>Q('.000147')
    assert contrast(5*Q('.001405')/4)>Q('1.9e-10')
    print(f'Isolated mass > .95, computed lower endpoint {float(1-total-outside-large):.9f}.')
    print(f'Pair event > .001405, computed lower endpoint {float(pair):.9f}.')
    print('Contrast lower bounds 1.47e-4 and 1.9e-10 verified.')
    return low,high


def certify_turn(lo,hi):
    # Interval calculation with rational endpoints at d=log(3/2).
    # E[v^k]=3d^k-k E[v^(k-1)], v has density 2 exp(v) on [0,d].
    a,b = [Q(j,S) for j in logbox(2,3)]
    moments = [(Q(1),Q(1))]
    for k in range(1,9):
        low,high = moments[-1]
        moments.append((3*a**k-k*high,3*b**k-k*low))
    lower = upper = Q()
    # Bracket E sin^2(d (u-v)) by alternating truncations through 6 and 8.
    for k in (2,4,6,8):
        low = high = Q()
        for j in range(k+1):
            factor = Q(comb(k,j),k-j+1)
            x = factor*a**(k-j)*moments[j][0]
            y = factor*b**(k-j)*moments[j][1]
            low += x if j%2==0 else -y
            high += y if j%2==0 else -x
        assert 0<low<=high
        z = Q(2**(k-1),factorial(k))
        x,y = low*z*a**k,high*z*b**k
        lower += x if k%4 else -y
        if k<8:
            upper += y if k%4 else -x
    # The maximal angle squared is bounded by lambda^2 d^4.
    lam0,lam1 = [Q(j,2*D) for j in weight(3,2)]
    assert 0<lower<upper<1 and b*b<1
    angle2 = lam1**2*b**4
    p0 = Q(3,2)*lo*lam0**2*lower*(1-angle2/3)
    p1 = Q(3,2)*hi*lam1**2*upper
    z0 = lo*lam0**2*lower*(1-angle2/12)/2
    z1 = hi*lam1**2*upper/2
    assert Q('3.9207e-11')<p0<p1<Q('3.9209e-11')
    assert Q('1.3069e-11')<z0<z1<Q('1.3070e-11')
    # p <= -log(1-p) <= p/(1-p)
    h0 = Q(logbox(1,2)[0],S)*(1-p1)/p1
    h1 = Q(logbox(1,2)[1],S)/p0
    assert Q('1.7678e10')<h0<h1<Q('1.7680e10')
    print(f'Rational bounds for 3/2. Transfer [{float(p0):.10g}, {float(p1):.10g}].')
    print(f'Record difference [{float(z0):.10g}, {float(z1):.10g}].')
    print(f'Half of the mean squared leading coefficient [{float(h0):.3f}, {float(h1):.3f}] steps.')
    return float(p0),float(p1)


def modular(tau,q):
    return np.sin(tau*log(q))


def turn_table(delta,cert):
    rows = []
    d = log(1.5)
    for a,b in [(3,2),(2,1)]+[(n,n-1) for n in range(4,65)]:
        lam = sum(weight(a,b))/(4*D)
        def run(m):
            x,w = np.polynomial.legendre.leggauss(m)
            u = (1+x)*d/2
            tau = u[:,None]-u
            mass = w[:,None]*w*(d/2)*np.exp(u)
            assert abs(mass.sum()-1)<1e-13
            ang = lam*modular(tau,a/b)
            return np.array([delta*np.sum(mass*2*np.sin(ang/2)**2),
                             1.5*delta*np.sum(mass*np.sin(ang)**2)])
        response,p = run(32)
        assert np.max(abs(run(16)/[response,p]-1)) < 1e-12
        if (a,b)==(3,2):
            assert cert[0]<p<cert[1]
        rows.append((a,b,lam,response,p,log(.5)/log1p(-p)))
    save('turns','numerator denominator lambda record_difference transfer half_steps',rows)
    print(f'{len(rows)} pair ratios, 16 and 32 point quadrature agree.')
    return rows

def finite_gate(delta):
    # Use the full 27 labels, including one inactive label on each leg.
    U = np.eye(27)
    U[[0,13]] = U[[13,0]]
    family = list(np.diag(b) for b in np.eye(3,dtype=complex))
    off = np.zeros((3,3),dtype=complex)
    off[1,0] = 1
    family.extend((off+off.T,1j*(off-off.T)))
    ops = []
    for leg,X in product(range(3),family):
        a = [np.eye(3)]*3
        a[leg] = X
        ops.append(np.kron(np.kron(a[0],a[1]),a[2]))
    def real_rank(mats):
        table = np.array(mats).reshape(len(mats),-1)
        return np.linalg.matrix_rank(np.hstack((table.real,table.imag)))
    assert real_rank(ops)==13
    assert real_rank([X@U-U@X for X in ops])==7
    print('Additive one-arm matrices: 15 parameters, 8 conserved, 6 independent sums.')

    # Collapse all inactive configurations to one spectator for (9)-(10).
    U = np.eye(3)
    U[[0,1]]=U[[1,0]]
    Z = np.diag([1,-1,0])
    ref = np.diag([delta,2*delta,1-3*delta])
    for t in (0,.34,1.6,3.14159):
        c,s = np.cos(t),np.sin(t)
        for R in [np.array([[c,-s],[s,c]]), np.array([[0.,1.],[1.,0.]])]:
            W = np.kron(np.eye(2),(np.eye(3)+U)/2)+np.kron(R,(np.eye(3)-U)/2)
            assert np.max(abs(W.T@W-np.eye(6)))<1e-14
            for x in (np.array([1.,0.]),np.array([1.,1.])/np.sqrt(2),
                      np.array([2.,1j])/np.sqrt(5)):
                rho = np.outer(x,x.conj())
                full = W@np.kron(rho,ref)@W.T
                got = full.reshape(2,3,2,3).trace(axis1=1,axis2=3)
                exp = (1-1.5*delta)*rho+1.5*delta*R@rho@R.T
                assert np.max(abs(got-exp))<1e-14
                out = full.reshape(2,3,2,3).trace(axis1=0,axis2=2)
                diff = np.trace(Z@(out-ref))
                assert abs(diff-.5*delta*np.linalg.norm(R@x-x)**2)<1e-15
    print('24 field and record partial traces agree with the predicted probabilities.')


def orbit_checks():
    def arrow(s,q):
        return np.array([[int(a==b*q) for b in s] for a in s])
    def dom(s,q):
        V = arrow(s,q)
        return V.T@V
    rows = []
    count = edges = 0
    for n in range(2,9):
        for idx in combinations(range(1,9),n):
            count += 1
            s = tuple(map(Q,idx))
            I = np.eye(n,dtype=int)
            G = np.zeros((n,n))
            A = np.zeros((n,n))
            stack = []
            for q in sorted({b/a for a,b in combinations(s,2)}):
                lam = sum(weight(q.numerator,q.denominator))/(4*D)
                V = arrow(s,q)
                G += lam*(V+V.T)
                A += lam*np.sin(.2*log(q))*(V-V.T)
                stack.append(V-V.T)
            assert np.linalg.matrix_rank(np.vstack(stack))==n
            for i,j in combinations(range(n),2):
                edges += 1
                d = dom(s,s[0]/s[i])@dom(s,s[-1]/s[i])
                V = (I-d)@arrow(s,s[j]/s[i])@d
                assert V.sum()==V[j,i]==1
                outside = I-V.T@V-V@V.T
                swap,turn=outside+V+V.T,outside+V-V.T
                assert np.array_equal(swap.T@swap,I)
                assert np.array_equal(turn.T@turn,I)
                assert np.array_equal(abs(turn),swap)
                assert np.array_equal(turn@turn,2*outside-I)
            # Test the first finite list of each size in the output table.
            if idx==tuple(range(1,n+1)):
                G2 = G@G
                bracket = G2@A-A@G2
                double = G2@bracket-bracket@G2
                assert (np.linalg.norm(double)==0)==(n==2)
                rows.append((n,len(stack),np.linalg.matrix_rank(np.vstack(stack)),
                             np.linalg.norm(A),np.linalg.norm(double)))
    assert count==247 and edges==1792
    print(f'{count} finite lists and {edges} selected edges checked.')
    save('lists','size ratios skew_stack_rank odd_norm double_commutator_norm',rows)


def history_checks():
    # Rescale the two-site phases for a finite algebraic stress test.
    # Both momenta use the same random choice. Compare powers to enumeration.
    plus = np.array([1.,1.])/np.sqrt(2)
    minus = np.array([1.,-1.])/np.sqrt(2)
    pp,mm = np.outer(plus,plus),np.outer(minus,minus)
    I = np.eye(2)
    def free(phase):
        return pp*np.exp(1j*phase)+mm*np.exp(-1j*phase)
    A,B = free(1.),free(np.sqrt(2.))
    q = .3
    p = np.kron(plus,plus)
    total = 0
    for a in (0.,.11,1.21,np.pi/2):
        c,s=np.cos(a),np.sin(a)
        R = np.array([[c,-s],[s,c]])
        M = ((1-q)*np.eye(4)+q*np.kron(R,R))@np.kron(A,B.conj())
        for n in range(1,9):
            check = edge = 0.
            for path in product((0,1),repeat=n):
                total += 1
                x = y = plus
                # Polynomial in 2 translations, keeping the leading term.
                fastest = plus
                for hit in path:
                    S = R if hit else I
                    x,y = S@A@x,S@B@y
                    fastest = S@pp@fastest
                prob = q**sum(path)*(1-q)**(n-sum(path))
                check += prob*(plus@x)*(plus@y).conj()
                edge += prob*abs(plus@fastest)**2
            assert abs(check-p@np.linalg.matrix_power(M,n)@p)<1e-13
            assert abs(edge-(1-q*s*s)**n)<1e-13
    print(f'{total} histories checked at two momenta and on the fastest path.')


def fluctuation():
    # Indicator on 1 < q <= 2. Imaginary part of covariance with i times it.
    limit = (log(2)-.5)/(2*np.pi)
    count = 0
    mass = 0.
    rows = []
    for a in range(2,1025):
        for b in range(1,a):
            if gcd(a,b)==1:
                count += 1
                if 2*b>=a:
                    mass += a/b-1
        if a in (8,16,32,64,128,256,512,1024):
            rows.append((a,count,mass/(2*np.pi*count),limit))
    assert abs(rows[-1][2]-limit)<1.e-5
    save('fluctuations','height primitive_pairs imaginary limit',rows)
    print(f'Ordered covariance at height 1024: {rows[-1][2]:.10f}, limit {limit:.10f}.')
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args=parser.parse_args()
    low,high=bounds()
    cert=certify_turn(low,high)
    rows=turn_table(float(low),cert)
    finite_gate(float(low))
    orbit_checks()
    history_checks()
    tests=fluctuation()
    if args.plot:
        from figures import draw
        draw(rows,tests)
    print('Finite checks passed. The continuum and long-time results require the proofs.')
