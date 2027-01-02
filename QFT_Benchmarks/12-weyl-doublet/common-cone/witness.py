"""Directed tests for the two speeds and a three-element phase average."""
import csv
from math import factorial
from fractions import Fraction as F
from functools import lru_cache
from marks import D, N, R, LAMBDA, V, log

# Input buckets are in units 1/D. Drop the last decimal on trig evaluation.
ROUND = 10**15
ERR = F(1, 10**8)


@lru_cache(None)
def trig(x):
    assert abs(x) < 20
    p, d = x.numerator, x.denominator
    def partial(parity):
        return F(sum((-1)**(j//2)*ROUND*p**j//(d**j*factorial(j))
                     for j in range(parity, 111, 2)), ROUND)
    return partial(0), partial(1)


def coefficients():
    with open("marks.csv") as file:
        data = list(csv.reader(file))[1:]
    values = []
    err = 0
    for row in data:
        k, l, h, b, lo, hi = map(int, row)
        assert abs(k) <= 5 and abs(l) <= 3 and 0 <= lo <= hi
        err += hi-lo
        values.append((k, l, h, b, F(lo, D)))
    assert err < 100000 and sum(r[-1] for r in values) < 1
    assert 20**111*ROUND < factorial(111)
    assert 64*(F(err, D)+F(60, ROUND)) < ERR
    return values


def tail_bounds():
    B = 2*log(R)/(V[0]**3*LAMBDA[0])
    ts = [B/(2*N*N)]
    for p, j in [(3, 5), (5, 3)]:
        assert p**j <= N < p**(j+1)
        ts.append(B*(F(1,(p-1)*N**2)+F(j,N**3)+F(5,4*(p**3-1)*p**(3*j))))
    assert ts[0] < F('.00323') and ts[1] < F('.00333') and ts[2] < F('.00168')
    print("z, d3, d5 tail bounds", *(float(t) for t in ts))
    return ts


def contrast(data, ts):
    curvature = sum(k*k*c for k, l, h, b, c in data)+ERR
    assert curvature < F('.483')
    rows = []
    for j, (x, y) in enumerate([('.275','.287'), ('.161','.168')]):
        a, b = F(x), F(y)
        def value(t):
            return sum((-1)**(j*e)*c*trig(k*t)[1] for k, l, h, e, c in data)
        left = value(a)+a*ts[1]+ERR
        right = value(b)-b*ts[1]-ERR
        slope = sum((-1)**(j*e)*c*k*trig(k*(a+b)/2)[0] for k,l,h,e,c in data)
        err = curvature*(b-a)/2+ts[1]+ERR
        assert left < F('.06725') and right > F('.06726')
        rows.append([a,b,left,right,slope-err,slope+err])
    assert rows[0][4] > F('.226') and rows[0][5] < F('.239')
    assert rows[1][4] > F('.400') and rows[1][5] < F('.411')
    ratio = rows[1][4]/rows[0][5]
    assert ratio > F('1.67')
    print("speed ratio above", float(ratio))
    with open('speeds.csv','w',newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('t_min t_max z_left_upper z_right_lower slope_min slope_max'.split())
        w.writerows([[float(x) for x in row] for row in rows])


def positive(a,b,c):
    # Positive definite symmetric matrix with diagonal a,c and off-diagonal b.
    return a > 0 and a*c > b*b


def linked(data, ts):
    wr, wi, r3, r5, i3, i5, q3, q35, q5 = [F(0)]*9
    for k, l, h, _, c in data:
        if h == 0:
            continue
        co, si = trig(h*(k*F('2.9044')+l*F('.77865')))
        wr += h*c*co
        wi += h*c*si
        r3 -= c*k*si
        r5 -= c*l*si
        i3 += c*k*co
        i5 += c*l*co
        q3 += c*k*k
        q35 += c*k*l
        q5 += c*l*l
    print("W at centre", float(wr), float(wi))
    print("two Jacobian rows", *(float(t) for t in (r3,r5,i3,i5)))
    assert wr**2+wi**2 < (F('.0001')-2*ERR)**2
    sigma, upper = F('.050')+2*ERR, F('.160')-2*ERR
    assert positive(r3*r3+i3*i3-sigma**2, r3*r5+i3*i5, r5*r5+i5*i5-sigma**2)
    assert r3*i5-r5*i3 > F('.004')
    assert positive(upper-q3, -q35, upper-q5)
    r = F('.10')
    # Precondition with the finite-series centre Jacobian.
    move = (F('.0001')+ts[0]+F('.160')*r*r/2)/F('.050')
    lip = (ts[1]+ts[2]+F('.160')*r)/F('.050')
    print("self-map radius and contraction", float(move), float(lip))
    assert move < F('.083') and lip < F('.421')
    # At common z, solve for the path modulus f.
    assert F('1.57407')**2*(F('.8')**2+F('.57')**2) < F('1.57')**2
    x = F('1.56947')*F('1.3')
    assert sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(9)) < -F('.4')
    assert F('1.57407')**2*(F('1.3')**2+F('.57')**2) < F('3.14')**2


if __name__ == "__main__":
    data, tails = coefficients(), tail_bounds()
    contrast(data,tails)
    linked(data,tails)
