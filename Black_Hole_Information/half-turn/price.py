"""Arithmetic comparison of the signed readouts. All ranks are over the rationals."""
from math import gcd
from itertools import product
import sympy as sp
from ports import words, ports, write


def cut():
    rows = []
    A = words()
    # Normalize by one fixed sign at each port on the upper orientation.
    for signs in product([1,-1],repeat=5):
        matrix = sp.Matrix([[1]+[int(j in ports(w))*(1 if 0 in w else signs[j-1])
                                 for j in range(1,6)] for w in A])
        r = matrix.rank()
        assert r == (5 if min(signs) > 0 else 6)
        extension = matrix.col_join(sp.Matrix([[1,0,0,0,0,0]]))
        assert extension.rank() == 6
        rows.append([''.join('+' if s == 1 else '-' for s in signs), r, 6])
    write('ranks','orientation_ratios active_rank extended_rank',rows)
    print('All 32 normalized edge sign assignments checked. One rank-five active case.')


def shear():
    X = sp.Matrix([[1,0,0,0,0,0]]+[[sp.Rational(1,2)]
            +[-sp.Rational(1,2)*int(j in ports(w)) for j in range(1,6)] for w in words()])
    Y = sp.Matrix([[1,0,0,0,0,0]]+[[sp.Rational(1,7)]
            +[sp.Rational(4,7)*int(j in ports(w)) for j in range(1,6)] for w in words()])
    F = sp.eye(6)
    for k in range(1,6):
        F[k,k] = -sp.Rational(8,7)
        F[k,0] = sp.Rational(5,21)
    assert X*F == Y and Y*F.inv() == X
    assert X.rank() == 6
    print('Pointer shear and its inverse carry the full rational gate, including idle blocks.')


def growth():
    # Positive primitive representatives. Independent signs leave denominators unchanged.
    rows = []
    for D in range(2,501):
        for B in range(1,D):
            a2 = D*D-3*B*B
            if a2 < 1:
                break
            A = sp.integer_nthroot(a2,2)[0]
            if int(A)**2 != a2 or gcd(int(A),B) != 1:
                continue
            A = int(A)
            assert D%4 != 0 and gcd(A,D)==1
            odd = D//gcd(2,D)
            assert (odd==1)==(A==B==1)
            a,b,d = 1,0,1
            den = []
            for n in range(1,61):
                a,b,d = A*a-3*B*b,B*a+A*b,d*D
                k = gcd(gcd(a,b),d)
                a,b,d = a//k,b//k,d//k
                assert a*a+3*b*b == d*d
                assert d in (odd**n,2*odd**n)
                den.append(d)
            rows.append([A,B,D,odd,den[1],den[2],den[5],den[11]])
    write('height','A B D odd_part denominator_2 denominator_3 denominator_6 denominator_12',rows)
    print(len(rows),'primitive rotations with denominator at most 500 checked through step 60.')


if __name__=='__main__':
    cut()
    shear()
    growth()
