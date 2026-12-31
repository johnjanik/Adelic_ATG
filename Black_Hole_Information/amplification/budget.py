"""Check the detection, asymptotic and resource estimates by rational bounds."""
import csv
from math import ceil, prod, factorial
from edge import F, PRIMES, ln, upper, lower, LCM, Z
from energy import mass, coupling, PI

if not __debug__:
    raise SystemExit("Enable assertions.")
a, b, B = F('5.46e-14'), F('6.02e-14'), F('1.2e-5')
xmax = F(1, 2**35)
target = F('1.37e13')
lo, hi = F('1.3695e13'), F('1.37001e13')


def schedule(t):
    assert 0 < t <= F(1, 2)
    m = 1 if t <= xmax else ceil(2*t/xmax)
    x = 2*m*t/(1 + m*m)
    n = 64*ceil(target/(64*x))
    assert 1 <= m <= 2**35 and (1+m*m).bit_length() <= 71
    assert (t == x <= xmax) or (xmax/2 < x <= xmax)
    assert lo <= n*x <= hi
    return m, n


def pointer():
    # atan(y/r) differs from y by at most 8 (sqrt(B) x)^3.
    assert target + 64*xmax <= hi
    assert B < F('.0035')**2
    angular = 8*F('.0035')**3*hi*xmax**2
    left, right = 2*a*lo-angular, 2*b*hi+angular
    spread = max(PI[1]/2-left, right-PI[0]/2)
    vis = 1-2*B*hi*xmax
    score = vis*(1-spread**2/2)
    print("Total argument error below", upper(angular, 18))
    print("Signed total angle", lower(left, 9), upper(right, 9))
    print("Distance to pi/2 below", upper(spread, 9))
    print("Visibility above", lower(vis, 9))
    print("Signed mean X above", lower(score, 9))
    # Round Householder normals at the two ends only, using a grid of
    # step 2^-56. A gap of two mesh units also permits interval rounding.
    assert 2*PI[1]/2**37/2 < xmax
    delta = F(2**20, 2**56)
    bias = F('.000044')
    assert 8**2*(delta**2+2*delta) < bias**2
    worst = (1-score)/2 + bias
    print("Error including dyadic boundaries below", upper(worst, 9))
    e = F('.0065')
    assert worst < e
    h = (e*ln(1/e,1)+(1-e)*ln(1/(1-e),1))/ln(2,0)
    assert 1-h > F('.94')
    print("Information above", lower(1-h, 9), "bits")
    print("Rate bounds using 0.94 bits", upper(1/F('.94'), 4), upper(37/F('.94'), 4))
    for t in [xmax/32, xmax, 2*xmax, F(1,2)]:
        m, n = schedule(t)
        print("Delay, rational parameter, records", t, m, n)
    assert hi*2/xmax < F('9.42e23')
    M = prod(PRIMES)
    # Least common moduli for testing either local endpoint.
    print("Joint local residue moduli", 90*M, 90, (90*M)**2)
    print("Address bits", *((k-1).bit_length() for k in [90*M, 90, (90*M)**2]))


def minimax():
    # Check the minimax constant for a sealed full-angle cycle.
    with open('edge.csv') as f:
        rows = [r for r in csv.DictReader(f) if int(r['thirtytwo_t']) == 0]
    assert [int(r['four_s']) for r in rows] == list(range(3992,4009))
    err = F('.000002350894')
    mesh_s = F('.24')*(6*F('.008'))**2/(8*4**2)
    j0 = F('1.340708313e-11')*(min(F(r['lower']) for r in rows)-mesh_s-err)
    j1 = F('1.340708314e-11')*(F(rows[0]['upper'])+err)
    print("Minimum limiting slope", lower(j0,23), upper(j1,23))
    assert a < j0 < j1 < b
    def sine(t, n):
        return sum((-1)**k*t**(2*k+1)/factorial(2*k+1) for k in range(n))
    th0, th1 = F('1.37046148'), F('1.37046149')
    assert sine(th0, 13) < F('.98') < sine(th1, 12)
    assert b/a < (PI[0]-th1)/th1
    print("Limiting 99% query-time product", lower(th0/(2*j1), 1), upper(th1/(2*j0), 1))


def other_prices():
    # Every source has ell <= log u_1 + (log u_3)/2. State arms iid.
    # On u>=56, log(u)/u <= 1. Charge all remaining lcm intervals.
    mean = sum((ln(j+1,1)**2-ln(j,0)**2)/(2*LCM[j]) for j in range(1,56))
    width = F(3,2)*(mean+F(4,2**56))/Z[0]
    print("Mean orbit log width below", upper(width,10))
    assert width < F('.806')
    # Independent immediately read tags. Natural KL <= chi squared.
    p = F('1.341e-11')
    k = (F('1.06')*F('.76'))**2/(F('.94')*(1-2*p))
    assert k < F('.7')
    n0 = 2*F('.98')**2/(F('.7')*p)
    print("Classical N t^2 above", lower(n0,1))
    assert n0 > F('2.04e11')
    r = F(3,2)
    d = 2*PI[0]-1002*coupling(r)[1]
    assert F('.65') < d < 2*PI[1]-998*coupling(r)[0] < F('.69')
    cost = mass(r)[0]*(r-1)*ln(r,0)*(d-d**3/6)**2
    print("Pulse relative entropy above", lower(cost,12), "nats per record")
    assert cost > F('2e-6')
    assert F('.0000000437746087')*1002**2 < F('.044')


if __name__ == '__main__':
    pointer()
    minimax()
    other_prices()
