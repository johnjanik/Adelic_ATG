"""Arithmetic checks for local inter-arm conversion.

Standard library only unless --plot is selected. The finite gate and bound
checks use fractions. Physical rows rendered as decimals are diagnostics.
"""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import fsum, lcm, prod, sqrt

ARMS = 'ABC'
READ = (0, 1, 1)
LEVELS = (((0, 0), (0, 1)), ((0, 1), (1, 0)), ((0, 1), (0, 0)))
WORDS = tuple(product(range(3), repeat=3))
ZERO, ONE = (0, 0, 0), (1, 1, 1)
R = range(3)


def save(name, header, rows):
    with open(name + '.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def swap(x):
    return ONE if x == ZERO else ZERO if x == ONE else x


def rank(rows):
    a = [[Q(e) for e in line] for line in rows]
    n = 0
    for c in range(len(a[0])):
        pivot = next((i for i in range(n, len(a)) if a[i][c]), None)
        if pivot is None:
            continue
        a[n], a[pivot] = a[pivot], a[n]
        v = [b / a[n][c] for b in a[n]]
        for i in range(n+1, len(a)):
            if a[i][c]:
                a[i] = [y-a[i][c]*z for y,z in zip(a[i], v)]
        n += 1
    return n


def gate():
    cuts = [[[0]*81 for _ in range(9)] for j in R]
    entries = []
    for x in WORDS:
        y = swap(x)
        assert swap(y) == x
        entries.append(list(x+y))
        for j in R:
            u, v = [3*x[i]+y[i] for i in R if i != j]
            cuts[j][3*x[j]+y[j]][9*u+v] = 1
    ranks = list(map(rank, cuts))
    assert ranks == [5,5,5]
    print('27-label reversible gate. Amplitude cut ranks', ranks)
    save('gate', 'A B C out_A out_B out_C', entries)


def log_step(j):
    # log(1+1/j) = 2 atanh(1/(2j+1)). Include the geometric remainder.
    u = Q(1, 2*j+1)
    l = sum(2*u**k/k for k in range(1,51,2))
    return l, l+2*u**51/(51*(1-u*u))


def weights():
    # j>80 has total mass at most 2^(2-81) in either normalization.
    V, Z, F = Q(0), [Q(0),Q(0)], [Q(0),Q(0)]
    L = 1
    for j in range(1,81):
        L = lcm(L, j)
        V += Q(1, L*j*(j+1))
        for i,y in enumerate(log_step(j)):
            Z[i] += y / L
            if 4 <= j <= 8:
                F[i] += y / L
    err = Q(1,2**79)
    Z[1] += err
    p,h,f = (Q('0.20931025'), Q('0.13833350'), Q('0.02546145'))
    lo = [log_step(2)[0]/(2*Z[1]), 1/(12*(V+err)), F[0]/Z[1]]
    hi = [log_step(2)[1]/(2*Z[0]), 1/(12*V), F[1]/Z[0]]
    for x,y,z in zip((p,h,f),lo,hi):
        assert x < y < z < x+Q('1e-8')
    assert Z[0]>Q("0.96857")
    left,right = Q('0.23864593'),Q('0.23864594')
    assert left*(1-left)**2 < lo[1] < hi[1] < right*(1-right)**2
    # Only downward substitutions in positive products.
    m = masses(p,h,f)
    delta = p*h*f/4
    assert Q('0.0001843067') < prod(lo)/4 < prod(hi)/4 < Q('0.0001843068')
    ell = [p/2, (1-right)**4, 3*f/4]
    assert all(sum(others(m,s)) < Q(1,20) for s in R)
    assert max(sum(others(masses(*hi),s)) for s in R) < Q(1,20)
    base = []
    for s in R:
        for j in R:
            q = delta*sum(others(m,s))*ell[j]*others(m,j)[READ[j]]
            center = delta*Q(9,10)*ell[s]*Q('0.95')**2
            far = q*Q('0.00175')**2
            if s == 1 and j == 2:
                assert far > Q('6.23e-16')
            if s == 2 and j == 1:
                assert far > Q('2.19e-14')
            assert center > (Q('1.5e-5'), Q('5.0e-5'), Q('2.8e-6'))[s]
            base.append([ARMS[s], ARMS[j],float(q),float(far),float(center)])
    w = Q('0.00175')
    k = w*w
    gain = delta*prod(sum(others(m,s)) for s in (1,2))
    dc1 = 1+(1-k)*(3/(4*f)-1)
    dc2 = 1+(1-k)/3
    db = 1+(1-k)*right/(1-right)
    assert gain*k*(4-dc2)/(3*dc1*dc2**3) > Q('1.247e-15')
    assert gain*k/db**4 > Q('3.292e-14')
    assert Q('3.1995e-8') < gain < Q('3.1996e-8')
    assert prod(hi)/4 * prod(sum(others(masses(*hi),s)) for s in (1,2)) < Q('3.1996e-8')
    save('bounds','port carrier H_lower satellite_lower center_direct_lower',base)
    z = float((left+right)/2)
    _,h,_ = map(float,lo)
    for _ in range(4):
        z -= (z*(1-z)**2-h) / ((1-z)*(1-3*z))
    print('p, h, f and delta', *(f'{float(v):.12g}' for v in [*lo,prod(lo)/4]))
    return float(lo[0]), z, float(lo[2])


def masses(p,h,f):
    pairs = [(p,p/2), (h,h), (f/4,f)]
    return [(*x, 1-sum(x)) for x in pairs]


def others(m,s):
    return [prod(m[j][i] for j in R if j != s) for i in [0,1]]


def data(p,z,f):
    h = z*(1-z)**2
    Z = [(1-2*p, Q(1,2)), (z,z), (1-4*f/3, Q(1,4))]
    return masses(p,h,f), Z, p*h*f/4


def oscillator(z,k):
    D = 1+(1-k)*z/(1-z)
    a, b = 1/D, (D-1)/D**2
    return ((a,a-k/D**2), (b,b+k*(2-D)/D**3))


def from_splitter(z,k):
    # Independent Fock expansion for a beam splitter with n bath photons.
    t = 1-k
    items = [[] for _ in range(4)]
    for n in range(1600):
        wt = (1-z)*z**n
        a = k**n
        b = k**(n-1) if n else 0
        vals = [a,(n+1)*t*a,n*t*b,b*(k-n*t)**2 if n else k]
        for v,col in zip(vals,items):
            col.append(v*wt)
    return [fsum(v) for v in items]


def matrices(m,Z,W):
    out = []
    for j in R:
        fields = [oscillator(z,W[j]**2) for z in Z[j]]
        # Rows are outcomes, columns are inputs. Conditional law on *
        # is still the equilibrium conditional law after the full exchange.
        K = [[0]*3 for _ in R]
        for b in [0,1]:
            for a in [0,1]:
                K[b][a] = prod(fields[i][LEVELS[j][b][i]][LEVELS[j][a][i]]
                               for i in [0,1])
            K[b][2] = (m[j][b]-K[b][0]*m[j][0]-K[b][1]*m[j][1])/m[j][2]
        for a in R:
            K[2][a] = 1-K[0][a]-K[1][a]
        out.append(K)
    return out


def gaps(M):
    return [[K[b][b]-K[b][1-b] for b in (0,1)] for K in M]


def response(d, M, s, gamma=None):
    m, Z, delta = d
    g = gaps(M) if gamma is None else gamma
    a,b = others(m,s)
    direct = (1-a-b)*g[s][READ[s]] - a*g[s][0] - b*g[s][1]
    # Sum the two joint differences by telescoping, even at tiny weights.
    L = 0
    for u in (0,1):
        for j in R:
            L += g[j][u] * prod(M[i][u][u if i<j else 1-u] for i in R if i != j)
    return delta*(direct+(a+b)*L)


def direct_law(m, M, s):
    # Independently prepare the record by a 27-state exchange. Apply two
    # more permutations with a stochastic product map between them.
    prior = {x:prod(m[i][x[i]] for i in R) for x in WORDS}
    diff = [sum(prior[x] for x in WORDS if swap(x)[s]==b)-m[s][b] for b in R]
    pop = {swap(x): diff[x[s]]*prod(m[i][x[i]] for i in R if i!=s) for x in WORDS}
    for i in R:
        nxt = {}
        for x in WORDS:
            nxt[x] = sum(M[i][x[i]][y]*pop[x[:i]+(y,)+x[i+1:]] for y in R)
        pop = nxt
    return (-1)**READ[s]*sum(pop[x] for x in WORDS if swap(x)[s]==READ[s])


def check_finite(actual):
    # A rational model tests all coincidences including zero and unit weights.
    d = data(Q('0.21'), Q('0.25'), Q('0.03'))
    m,Z,delta = d
    count = 0
    for W in product([Q(0), Q(1,7), Q(1,2), Q(9,10), Q(1)], repeat=3):
        M = matrices(m,Z,W)
        g = gaps(M)
        for j in R:
            K = M[j]
            b = READ[j]
            assert all(K[x][y]>=0 and K[x][y]*m[j][y]==K[y][x]*m[j][x]
                       for x,y in product(R,repeat=2))
            assert g[j][b] >= g[j][1-b] >= 0
            assert all(K[b][b]>=m[j][b] for b in (0,1))
        for s in R:
            a = direct_law(m,M,s)
            assert a == response(d,M,s)
            assert (a>0) == any(W)
            count += 1
    print(count,'exact 27-state comparisons on the rational test grid.')
    worst = 0
    tests = 0
    m,Z,_ = actual
    for w in [0,0.00175,0.08,0.33,0.75,0.95,0.999,1]:
        for row in Z:
            for z in row:
                pred = [float(x) for t in oscillator(z,w*w) for x in t]
                obs = from_splitter(float(z),w*w)
                worst = max(worst,*(abs(x-y) for x,y in zip(pred,obs)))
                tests += 1
    assert worst < 5e-14
    print(tests,'beam-splitter checks to absolute error below 5e-14.')
    for W in product([0.,0.00175,0.3,0.95,1.], repeat=3):
        M = matrices(m,Z,W)
        for s in R:
            a = direct_law(m,M,s)
            assert abs(a-response(actual,M,s)) < 2e-15
    print('375 floating comparisons using arithmetic populations.')


def stable_gaps(Z,W):
    out = []
    for j in R:
        k = W[j]*W[j]
        a,b = [1+(1-k)*z/(1-z) for z in Z[j]]
        row = [k/(a*b*b),k*(2-b)/(a*b**3)]
        if j == 1:
            row = [k/a**4]*2
        out.append(row[::-1] if j==2 else row)
    return out


def contrasts(d):
    m,Z,_ = d
    rows = []
    for s,j in product(R,repeat=2):
        if s==j:
            continue
        for w in [10.**(-k/20) for k in range(120,-1,-1)]+[0.00175,0.95]:
            W = [w if i==j else 0 for i in R]
            ans = float(response(d,matrices(m,Z,W),s,stable_gaps(Z,W)))
            assert ans>0
            if min(s,j) == 1:
                gain = d[2]*prod(sum(others(m,i)) for i in (1,2))
                D,E = [1+(1-w*w)*z/(1-z) for z in Z[j]]
                closed = gain*w*w*((4-E)/(3*D*E**3) if j == 2 else 1/D**4)
                assert abs(ans/closed-1) < 1.e-13
            rows.append([ARMS[s],ARMS[j],w,ans,ans/(w*w)])
            if w in (0.00175,1.) and min(s,j)==1:
                print(f'{ARMS[s]} via {ARMS[j]} at mass {w:g}. Contrast {ans:.11g}')
    save('contrast','port carrier mass isolated_contrast ratio_to_mass_squared',rows)
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args = parser.parse_args()
    gate()
    actual = data(*weights())
    check_finite(actual)
    curves = contrasts(actual)
    from monitoring import run
    monitors,depths = run(save,log_step)
    if args.plot:
        from figures import draw
        draw(curves,monitors,depths)
    print('Passed. The limiting channel and the access assumptions are analytic inputs.')
