"""Rigorous finite experiment, with no Fourier quadrature or floating point in the proof."""
from collections import defaultdict
from fractions import Fraction as F
from math import factorial, gcd, isqrt, prod
from spectrum import nu, coupling, integral, V, round_up, save
from witness import residues

primes = [2, 3, 5, 7]
radix = 256
code = [radix**i for i in range(4)]
step = code[1]-code[0]
scale = 10**19
degree = 21
assert degree*4 < radix//2


def sqrt_up(x):
    return F(isqrt(x.numerator*scale**2//x.denominator)+1, scale)


def certify_marks():
    # Frequency zero cancels exactly. Separate the orthogonal high-prime
    # contribution before truncating the remaining four-prime polynomial.
    N = 64
    rest = outside = rounding = F(0)
    edges = []
    for a in range(2, N+1):
        for b in range(1, a):
            if nu(a) == nu(b) or gcd(a, b) != 1:
                continue
            lo, hi = coupling(F(a, b))
            if prod(p**nu(a*b, p) for p in primes) != a*b:
                outside += round_up(2*hi**2)
            elif a > 16:
                rest += round_up(2*hi**2)
            else:
                k = sum(z*(nu(a, p)-nu(b, p)) for z, p in zip(code, primes))
                val = round(scale*(lo+hi)/2)
                rounding += 2*max(abs(lo-F(val, scale)), abs(hi-F(val, scale)))
                edges.extend([(k, val), (-k, val)])
        integral.cache_clear()
    # Bound either tail independently by the whole tail variance.
    v = 1/(3*N**6*V[0]**6)
    return edges, rounding+sqrt_up(rest+v), outside+v


def amplitudes(edges, s):
    # Real Fourier coefficients of (sH)^n/n!, with a separate i^n.
    cur = {0: scale}
    total = [defaultdict(int), defaultdict(int)]
    total[0][0] = scale
    cost = F(0)
    R = F(s*sum(v for _, v in edges), scale)
    for n in range(1, degree+1):
        terms = defaultdict(int)
        for jump, value in edges:
            factor = value*s
            for k, c in cur.items():
                terms[k+jump] += c*factor
        cur = {}
        remainder = 0
        for k, c in terms.items():
            v, w = divmod(c, scale*n)
            if v < 10**6:
                remainder += c
                continue
            remainder += w
            cur[k] = v
            total[n % 2][k] += (-1)**(n//2)*v
        cost = R*cost/n + F(remainder, n*scale**2)
    return total, cost+R**(degree+1)/factorial(degree+1)


def moments(amp):
    a, b = amp
    data = [0, 0, 0]
    for k in set(a) | set(b):
        d = (k+128)//radix % radix
        if d == radix-1:
            data[1] += a[k]**2+b[k]**2
        if d == radix-2:
            data[0] += a[k]**2+b[k]**2
            data[2] += b[k]*a[k+step]-a[k]*b[k+step]
    return [F(x, scale**2) for x in data]


def main():
    edges, norm, outside = certify_marks()
    assert len(edges) == 62
    print('low-mode remainder norm, outside variance', float(norm), float(outside))
    # Residues approximate exact values with error below 10^-12: if n >= 40
    # then either the shell j >= 3^5, or the independent geometric tail
    # has exponent >=36. The omitted shell mass is already budgeted.
    a, b, c = residues(True, 40), residues(False, 40), residues(True, 40, True)
    assert F(1, 3**36) < F(1, 10**15)
    rows = []
    for s in (140, 180):
        amp, poly = amplitudes(edges, s)
        error = s*s*outside+2*s*norm+2*poly+poly**2
        p, q, im = moments(amp)
        assert min(p, q, im) > error
        print('s, P(-2), P(-1), Im C(-2), Taylor error, entry error',
              s, *[format(float(x), '.11g') for x in (p, q, im, poly, error)])
        for f in (F(1), F(1, 2)):
            def prob(u, v):
                return (a[0]+a[1]*f*f)*(b[0]+b[1]*f*f)*c[0]*u + \
                    a[0]*b[0]*(c[0]+f**4*c[1])*v
            mass = a[0]*b[0]*c[0]
            lo = prob(p-error, q-error)-F(1, 10**10)
            hi = prob(p+error, q+error)+F(1, 10**10)
            g = (mass*((p+q)/2+im-2*error)-F(1, 10**10))/hi
            m = (8*mass*(im-error)-F(1, 10**10))/hi
            assert m > 2 and g > F(1, 2)
            if s == 180 and f == F(1, 2):
                assert m > 3
            rows.append([s, f, f**4*lo, f**4*hi, g, m])
            print('  filter', f, 'success interval, GHZ and Mermin lower',
                  *[format(float(x), '.10g') for x in rows[-1][2:]])
    save('certified', 's filter success_lo success_hi fidelity_lo mermin_lo', rows)


if __name__ == '__main__':
    main()
