"""Certify the complete resonance diagram with polynomial identities."""
import sympy as sp
from readout import x, q, eigenvalues
from rigidity import write

u, v = eigenvalues(x, q)
u, v = [[sp.factor(z) for z in L] for L in (u, v)]
R = [u[i]/v[i] for i in range(3)]
N = sp.factor(u[0]*u[1]*v[2]-v[0]*v[1]*u[2])
S = sp.factor(u[0]*u[1]*u[2]-v[0]*v[1]*v[2])
F = sp.cancel(3*N/(2*x**2*(1-x**2)))
t, y = sp.symbols('t y')
quarter = sp.Rational(1, 4)


def positive(expr):
    """Map (x,q) to positive odds. Require nonnegative polynomial coefficients."""
    a, b = sp.fraction(sp.cancel(expr))
    def poly(m):
        P = sp.Poly(m, x, q)
        dx, dq = P.degree_list()
        return sp.Poly(sum(v*y**i*t**j*(1+y)**(dx-i)*(1+t)**(dq-j)
                           for (i,j), v in P.terms()), y, t)
    if poly(a).LC() < 0:
        a, b = -a, -b
    for c in (a, b):
        assert min(poly(c).coeffs()) > 0
        for endpoint in (0, 1):
            assert min(poly(c.subs(q, endpoint)).coeffs()) > 0


def exact():
    for z in u+v:
        positive(z)
    for z in (u[2]-v[2], u[1]*v[0]-u[0]*v[1], u[2]*v[1]-u[1]*v[2],
              u[0]*u[2]*v[1]-v[0]*v[2]*u[1], -N.subs(q, 0), N.subs(q, 1), -N.subs(q, quarter)):
        positive(z)
    signed = R[0]*R[1]/R[2]
    total = R[0]*R[1]*R[2]
    for A in (signed, total):
        positive(sp.cancel(sp.diff(A, q)/A))
    assert sp.factor(F.subs(x, 0)-3*(q+2)*(4*q-1)) == 0
    assert sp.cancel(F.subs(q, (3*x-1)/2)+3*(1-x)**2*(7*x**3+27*x*x+17*x+9)/2) == 0
    assert sp.factor(F.subs(x, 1)+8*(q-1)**2*(2*q+3)) == 0
    assert sp.cancel(S.subs(q,0)+2*x*(x-1)**2*(x+1)*(x*x+4*x+1)
                     *(3*x**3+x*x+4*x-6)/3) == 0
    assert sp.cancel(S.subs(q,quarter)+x*(x-1)**2*(x+1)
                     *(4*x**5+19*x**4+20*x**3+17*x**2-39*x-12)/2) == 0
    # For fixed q>1/4 there is exactly one root in x. Verify one sign change.
    B = sp.Poly(sp.cancel((1+y)**5*F.subs(x, y/(1+y))), y)
    assert sp.factor(B.nth(0)-3*(q+2)*(4*q-1)) == 0
    for j in (3, 4, 5):
        g = sp.Poly(sp.cancel(-(1+t)**3*B.nth(j).subs(q, t/(1+t))), t)
        assert all(i > 0 for i in g.coeffs())
    for poly in (B.nth(1), B.nth(2)):
        positive(sp.diff(poly, q))
    assert B.nth(1).subs(q, sp.Rational(3,5)) > 0 and B.nth(2).subs(q, sp.Rational(3,5)) < 0
    # Weak pulse orders obtained from the numerator, whose normalizer is one at zero.
    assert sp.expand(sp.expand(N).coeff(x,2)-2*(q+2)*(4*q-1)) == 0
    assert sp.expand(N.subs(q,quarter)).coeff(x,3) == -sp.Rational(71,4)
    z = quarter+sp.Rational(71,72)*x+sp.Rational(119,2916)*x*x
    assert sp.series(F.subs(q,z), x, 0, 3).removeO().expand() == 0
    print('Positive densities, strictly ordered signed rates and two possible resonance signs verified.')
    print('Oriented branch strictly increasing. q = 1/4 + 71 x/72 + 119 x^2/2916 + O(x^3).')


def isolate(expr, left=0, right=1, bits=110):
    """Exact rational bisection with known unique root and opposite endpoint signs."""
    left, right = sp.Rational(left), sp.Rational(right)
    p = sp.Poly(expr)
    assert p.eval(left)*p.eval(right) < 0
    for _ in range(bits):
        mid = (left+right)/2
        if p.eval(mid)*p.eval(left) < 0:
            right = mid
        else:
            left = mid
    assert p.eval(left)*p.eval(right) < 0 and right-left <= 2**(-bits)
    return (left+right)/2


def table():
    y0 = isolate(3*x**3+x*x+4*x-6)
    y1 = isolate(4*x**5+19*x**4+20*x**3+17*x*x-39*x-12)
    print('Reversed branch starts at x =', y0.evalf(13), 'and crosses q=1/4 at x =', y1.evalf(13))
    rows = []
    for a in ['.00000001','.00001','.001','.01','.05','.1','.2','.3','.4','.5','.6','.7','.8','.85','.86','.9','.93','.94','.95','.99','.999']:
        b = sp.Rational(a)
        p = isolate(F.subs(x, b))
        rates = [sp.log(z.subs({x:b,q:p})).evalf(40) for z in R]
        assert 0 < rates[0] < rates[1] < rates[2]
        assert abs(rates[0]+rates[1]-rates[2]) < 1.e-24
        rev = ''
        if b > y0:
            other = isolate(S.subs(x,b))
            assert 0 < other < p
            reverse = [sp.log(z.subs({x:b,q:other})).evalf(40) for z in R]
            assert reverse[0] < reverse[1] < 0 < reverse[2]
            assert abs(sum(reverse)) < 1.e-24
            rev = f'{float(other):.12g}'
        info = (1-p)*sp.log(sp.Rational(5, 3), 2)
        rows.append([*[f'{float(z):.12g}' for z in (b,p,info,*rates)], rev])
    write('resonance', 'x q_star bits_at_root omega1 omega2 omega3 reversed_q', rows)


if __name__ == '__main__':
    exact()
    table()
