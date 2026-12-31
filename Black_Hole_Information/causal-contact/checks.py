"""Checks for the causal-contact study. No results depend on writing to another study."""
import csv
from fractions import Fraction as Q
import math
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'fronts'))
import check_fronts as win


def check(flag, why):
    if not flag:
        raise ArithmeticError(why)


def save(name, header, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def bounds():
    # Enclose all shell integrals independently of the old printed decimals.
    b = Q(3, 2)
    H, U, K = win.mass(b)
    B, J, _ = win.mass(b*b)
    V = win.mass(b, 1/b)[0]
    Z = win.mass(b*b, 1/b**2)[1]
    cs = Q(12, 25)
    a = H[0]-V[1], H[1]-V[0]
    d = J[0]-Z[1], J[1]-Z[0]
    lam = H[0]**2*B[0], H[1]**2*B[1]
    slope = [lam[i]*a[i]*d[i]*cs**2*U[i]*(1-1/b) for i in (0,1)]
    check(Q('4.73798e-6') < slope[0] < slope[1] < Q('4.73799e-6'), 'linear coefficient')
    print('Linear coefficient in (4.73798, 4.73799) x 10^-6.')

    # Rotate through the three receivers, keeping two independently encoded signs.
    joint = win.mass(b, 1/b)[1]
    cells = [(U[0]-joint[1],U[1]-joint[0]), a, d]
    asym = [U[0]*(1-1/b), -2*a[0], J[0]*(1-1/b**2)]
    rot = []
    for j in range(3):
        t = Q('0.03')
        z = 2*t*Q('0.027')
        product = [cells[j-1][i]*cells[j-2][i] for i in (0,1)]
        L = lam[0]*cs**2*product[0]*asym[j]
        low = abs(L)*t*(1-2*(Q('0.406')*t)**2)
        cap = (2*cs)**2*product[1]*z**2/2/(1-z/3)
        check(low-cap > Q('1e-7') and cap < Q('9.25e-8'), 'all receivers')
        rot.append([j+1]+[f'{float(v):.11g}' for v in
                         [cells[j][0],L,low,cap,low-cap,low-2*cap]])
    save('receivers','arm cell_mass slope_signed first_abs cap lower_abs gap',rot)
    print('At t=0.03 each receiver gives absolute contrast > 1e-7 and pairwise cap < 9.25e-8.')

    # First sign travels from 1 to 2, reset 1 and 3, then the return is read on arm 1.
    a1 = [cs*t for t in cells[0]]
    a3 = [cs*t for t in cells[2]]
    L1 = [u*(1-1/b) for u in U]
    L2 = [2*x for x in a]  # absolute magnitude
    qcoef = [lam[i]**2*a1[i]*a3[i]**2*L1[i]*L2[i] for i in [0,1]]
    check(Q('9.752e-10') < qcoef[0] < qcoef[1] < Q('9.754e-10'), 'echo coefficient')
    echoes = []
    for t in map(Q, ['0.0005','0.001','0.0015','0.002','0.0025','0.003']):
        z = 2*Q('0.027')*t
        tail2 = z*z/2/(1-z/3)
        amp = qcoef[0]*t**2*(1-2*Q('0.406')**2*t**2)
        source = 8*lam[1]*a1[1]*a3[1]*t
        target = lam[1]*a3[1]*L1[1]*t/2
        ds = 4*a1[1]*tail2
        dt = tail2/2
        rem = ds*target+source*dt+ds*dt
        echoes.append([f'{float(x):.12g}' for x in [t,amp,rem,amp-rem]])
        if t==Q('0.002'):
            check(amp-rem > Q('1.3e-15'), 'certified return')
    save('return','duration first_lower remainder lower',echoes)
    print('After resetting arms 1 and 3, the return contrast is below -1.3e-15 at two legs of 0.002.')

    # Norm, second moment, and sum of crossing envelopes except the main ratio.
    M, E, D = Q('0.027'), Q('5.2e-7'), Q('3.83e-9')
    cutoff = 32
    norm = energy = rest = count = 0
    for i in range(2, cutoff+1):
        for j in range(1, i):
            if math.gcd(i, j) != 1:
                continue
            r = Q(i, j)
            h, u, k = [p[1] for p in win.mass(r)]
            l, m, _ = [p[1] for p in win.mass(r*r)]
            weight = h**2*l
            norm += 2*weight
            t = weight**2*h*m*(1/r+1/r**2)
            energy += t*u
            if r != b:
                rest += t*k
            count += 1
    v = win.V[0]
    tail = 2/(7*v**7*cutoff**7)
    check(norm+1/(v**3*cutoff**2) < M and energy+tail < E and rest+tail < D, 'infinite tails')
    F = lam[0]**2*K[0]
    x = F*a[0]*J[0]*(1/b+1/b**2)
    y = F*H[0]*(d[0]+(J[0]-b**2*Z[1])/b)
    X, Y = Q('1.9926e-7'), Q('3.7756e-7')
    check(x > X and y > Y, 'quadratic coefficients')
    print(f'Norm, moment and crossing envelopes checked with {count} labels and analytic tails.')
    omega = Q('0.406')
    check(Q(win.log_box(2,3)[1], win.D) < omega, 'log upper bound')
    rows = []
    for t in map(Q, ['0.005', '0.01', '0.02', '0.03', '0.04', '0.05', '0.06', '0.1']):
        first = slope[0]*t*(1-2*(omega*t)**2)
        z = 2*M*t
        cap = (2*cs)**2*a[1]*d[1]*z**2/2/(1-z/3)
        if t == Q('0.03'):
            check(first-cap > Q('1.09e-7') and cap < Q('3.28e-8'), 'finite witness')
            print('At t=0.03 the three-arm contrast exceeds 1.09e-7. Pairwise bound below 3.28e-8.')
        rows.append([f'{float(v):.11g}' for v in [t, first, cap, first-cap, first-2*cap]])
    save('direct', 'time first_order_lower relay_upper signal_lower gap_lower', rows)
    rows = []
    for t in map(Q, ['0.01', '0.05', '0.1', '0.25', '0.5', '1', '1.5', '2']):
        sinc2 = (1-(omega*t)**2/24)**2
        def rem(n):
            return (2+n)*E*Q(4,3)*M*t**3/(1-M*t/2)
        c = t*t*(X*sinc2-D)-rem(1)
        k = t*t*(Y*sinc2-b*b*D)-rem(b*b)
        if t == 1:
            check(c > Q('1.35e-7') and k > Q('2.82e-7'), 'position contrasts')
            print('At t=1 the position contrasts satisfy Delta2 > 1.35e-7 and Delta3 < -2.82e-7.')
        rows.append([f'{float(v):.11g}' for v in [t, sinc2, rem(1), c, rem(b*b), k]])
    save('position', 'time sinc_squared_lower remainder2 lower2 remainder3 lower_minus3', rows)


def matrix_test():
    # Synthetic arithmetic graph. Third-arm labels are squares of these labels.
    labels = [2,3,4,6,7,8]
    n = len(labels)
    b = Q(3,2)
    marks = sorted({Q(i,j) for i in labels for j in labels if i>j})
    I = np.eye(n)
    U = np.diag(1/np.array(labels))
    X = U/np.trace(U)
    Y = I/n
    Z = U@U/np.trace(U@U)
    def w(r):
        return np.array([[float(i==r*j) for j in labels] for i in labels])
    def triple(a,b,c):
        return np.kron(np.kron(a,b),c)
    def trace(x,y):
        z = np.einsum('ij,ji->',x,y)
        check(abs(z.imag)<1.e-11,'real trace')
        return z.real
    def ad(x,y):
        return 1j*(x@y-y@x)
    def spectral_unit(m):
        w,v = np.linalg.eigh(m)
        return lambda t: (v*np.exp(1j*t*w))@v.conj().T
    def mass(r):
        return (w(r).sum()/n)**3
    G = sum(mass(r)*triple(w(r),w(r),w(r).T) for r in marks)
    G += G.T.copy()
    R = triple(X,Y,Z)
    K = np.diag(np.log(np.diag(R)))
    R1 = triple(np.diag(np.log(8/np.array(labels))),I,I)
    T = w(b)
    E = (T.T@T)@(I-T@T.T)
    c,s = 3/5,4/5
    def prepare(r,sign):
        v = (c*I+sign*s*T)@E
        check(np.allclose(v.T@v,E),'initial projection')
        out = v@r@v.T+(I-E)@r@(I-E)
        check(abs(out.trace()-1)<1.e-13 and np.linalg.eigvalsh(out).min()>-1.e-14,'channel')
        return out
    D = triple(X,prepare(Y,1)-prepare(Y,-1),prepare(Z,1)-prepare(Z,-1))/2
    A = triple(I/2+(T-T.T)/(4j),I,I)
    slope = mass(b)*(c*s)**2*trace(Y,E)*trace(Z,E)*trace(X,T.T@T)*(1-1/float(b))
    check(abs(trace(D,ad(K+G,A))-slope)<1.e-15 and slope>0,'linear intervention')
    # A chain of two pair terms. Each uses exactly two arms.
    P = triple(T,T,I)+triple(I,E,T.T)
    P = (P+P.T)*np.linalg.norm(G,2)/np.linalg.norm(P+P.T,2)
    check(abs(trace(D,ad(K+P,A)))<1.e-14,'pairwise derivative')
    def shift_density(r):
        a = I-T.T@T
        return T@r@T.T+a@r@a
    def difference(r):
        return prepare(r,1)-prepare(r,-1)
    pairs = []
    for j in range(3):
        targets = [X,shift_density(Y),Z]
        inputs = list(map(difference,[X,Y,Z]))
        inputs[j] = targets[j]
        read = [I,I,I]
        read[j] = I/2+(T-T.T)/(4j)
        test = triple(*read)
        power = mass(b)*c**2*s**2*trace(targets[j],T.T@T-T@T.T)
        for k,base in enumerate([X,Y,Z]):
            if k!=j:
                power *= trace(base,E)
        delta = triple(*inputs)*.5
        check(abs(trace(delta,ad(K+G,test))-power)<1.e-14,'rotated slope')
        check(abs(trace(delta,ad(K+P,test)))<1.e-14,'rotated pairwise cancellation')
        pairs.append((delta,test,power))
    eg = spectral_unit(K+G)
    ep = spectral_unit(K+P)
    check(np.linalg.norm(ad(K+G,R1-G))<1.e-13,'conserved depth difference')
    # Echo measurement. Partial trace to arm 2 by direct contraction.
    sign = triple(difference(X),shift_density(Y),prepare(Z,1))
    def keep_b(state):
        return np.einsum('ijkimk->jm',state.reshape((n,)*6))
    def exchange_update(state):
        return -ad(K+G,state)
    def reset(state):
        return triple(X,keep_b(state),prepare(Z,1))
    read_x = triple(I/2+(T+T.T)/4,I,I)
    coeff = trace(exchange_update(reset(exchange_update(sign))),read_x)
    predicted = (mass(b)**2*(c*s)**3*trace(X,E)*trace(Z,E)**2*
                 trace(X,T.T@T-T@T.T)*trace(shift_density(Y),T.T@T-T@T.T))
    check(abs(predicted-coeff)<1.e-15 and predicted<0,'echo sign and magnitude')
    print(f'Finite graph return slope in the product of durations: {coeff:.11g}.')
    phase = np.diag(np.exp(1j*math.pi*np.log(labels)/math.log(float(b))))
    echoes = []
    for t in [.002,.02,.2,1.,2.]:
        u = eg(t)
        u1 = u@sign@u.conj().T
        delta_b = keep_b(u1)
        clean = u@reset(u1)@u.conj().T
        echo = trace(clean,read_x)
        twirl = (delta_b+phase@delta_b@phase.conj().T)/2
        check(np.linalg.norm(twirl)<1.e-13, 'one random phase bit blocks the reply')
        dephased = triple(X,np.diag(delta_b.diagonal()),prepare(Z,1))
        blocked = trace(u@dephased@u.conj().T,read_x)
        check(abs(blocked)<1.e-13,'removing middle coherence')
        if t==.002:
            check(abs(echo/(t*t*coeff)-1)<1.e-4,'short return')
        echoes.append([f'{a:.11g}' for a in [t,echo,echo/t**2,blocked,np.linalg.norm(twirl)]])
    save('return_matrix','duration contrast scaled dephased twirl_residual',echoes)
    rows = []
    for t in [0.001,0.03,0.1,1.,2.,10.,73.,1000.]:
        u,v = eg(t),ep(t)
        a = trace(D,u@A@u.conj().T)
        p = trace(D,v@A@v.conj().T)
        drift = u@R1@u.conj().T-R1
        check(np.linalg.norm(drift-u@G@u.conj().T+G)<1.e-10,'depth law')
        omega = math.log(float(b))
        L = slope*(math.sin(2*omega*t)-math.sin(omega*t))/omega
        if t<=2:
            h = 1.e-4
            plus = expm(1j*t*(K+h*G))
            minus = expm(1j*t*(K-h*G))
            for idx,(delta,test,power) in enumerate(pairs):
                deriv = trace(delta,plus@test@plus.conj().T-minus@test@minus.conj().T)/(2*h)
                ph = math.sin(omega*t) if idx==1 else math.sin(2*omega*t)-math.sin(omega*t)
                check(abs(deriv-power*ph/omega)<1.e-12,'Duhamel phase')
        rows.append([f'{x:.11g}' for x in [t,a,a/t,p,p/t,L,np.linalg.norm(drift,2)]])
    save('matrix','time contrast slope_observed pairwise pairwise_scaled first_term drift',rows)
    print(f'Independent {n**3}-state check. Direct slope {slope:.11g}. Pairwise slope zero.')
    print('Checked the modular detuning phase and the conserved depth identity.')


def order_test():
    # Approximate a shift by an odd number of transfers starting at A and ending at B.
    a,b = math.log(3/2)/(2*math.pi), math.log(4/3)/(2*math.pi)
    theta = math.pi/(a-b)
    unit = np.exp(-1j*np.outer([0,theta],[a,b]))
    check(np.linalg.norm(unit.conj().T@unit/2-np.eye(2))<1.e-13,'two dilations')
    print(f'Common log shift isolating the two responses: {theta:.12g}.')
    rows = []
    for label in (Q(1),Q(2),Q(257,256)):
        target = math.log(label)/(2*math.pi)
        best = (math.inf,0,0)
        for N in [3,11,31,101,301,1001,3001,10001,30001]:
            # For each m choose the nearest allowed n in a fixed parity class.
            for m in range(-N,N+1):
                cap = N-abs(m)
                n = -cap+2*min(cap,max(0,round(((target-m*a)/b+cap)/2)))
                best = min(best,(abs(m*a+n*b-target),m,n))
            diff,m,n = best
            length = abs(m)+abs(n)
            check(length%2==1 and length<=N,'odd path')
            if N<=31:
                brute = min(abs(i*a+j*b-target) for i in range(-N,N+1)
                            for j in range(-N,N+1) if abs(i)+abs(j)<=N and (i+j)%2)
                check(abs(diff-brute)<1.e-14,'direct enumeration')
            rows.append([str(label),N,m,n,length,f'{diff:.12g}',f'{diff+length*1.e-7:.12g}'])
    save('odd','label budget m n length frequency_error bound',rows)
    # The half-line defect is rank one. Integrate the rescaled exponential mode.
    from scipy.integrate import quad
    rows = []
    for l in [.6,1.,4.,16.,64.,256.,1024.]:
        gaps = []
        for k in (a,b):
            mu = sum(c*quad(lambda y: math.exp(-y)*fun(k*y/(2*l)),0,np.inf,
                    epsabs=1.e-14,epsrel=1.e-13)[0] for c,fun in [(1.,math.cos),(-1j,math.sin)])
            check(abs(mu-2*l/(2*l+1j*k))<1.e-13,'exponential mode')
            gap = k/math.hypot(2*l,k)
            check(abs(1-abs(mu)**2-gap**2)<1.e-14,'rank one leakage')
            gaps.append(gap)
        rows.append([l]+[f'{v:.11g}' for v in gaps+[sum(gaps)/2]]+[1])
    save('leakage','lambda first second combined_upper projection_distance',rows)
    print('Odd-length path estimates and the rank-one defect of ordered projections checked.')


def delays():
    rows = []
    # Null coordinates u=T-X=e^s, v=T+X=-b e^{-s}; this is an identification test.
    for i,j in [(4,4),(4,3),(4,2),(4,1),(1,4)]:
        for s in [-1.,0.,1.]:
            def point(b,t):
                u,v = math.exp(t),-b*math.exp(-t)
                return np.array([(u+v)/2,(v-u)/2])
            lag = max(0.,math.log(j/i))
            rev = max(0.,math.log(i/j))
            dt,dx = point(j,s+lag)-point(i,s)
            check(dt>=-1.e-12 and abs(dt-abs(dx))<1.e-12,'null connection')
            late = point(j,s+lag-1.e-4)-point(i,s)
            check(late[0] < abs(late[1]),'no earlier arrival')
            check(abs(lag+rev-abs(math.log(i/j)))<1.e-13,'round trip')
            rows.append([i,j,s]+[f'{v:.11g}' for v in (lag,rev,dt,dx)])
    save('null','incoming outgoing log_u lag reverse_lag physical_duration distance_signed',rows)
    print('Checked boost-covariant null links and minimum return times on 15 placements.')


if __name__ == '__main__':
    bounds()
    matrix_test()
    order_test()
    delays()
