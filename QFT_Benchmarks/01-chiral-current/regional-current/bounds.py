"""Certified regional currents, using the full rational series and 01.N bounds."""
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'relational-frame'))
from tracker import V, save
from spectrum import coupling, nu, integral, round_up, tail
from bell import cosine, weights

WIDTHS = (11, 13, 15, 19, 23, 31)


def sqrt_hi(x):
    return F(isqrt(int(x*10**24))+1, 10**12)


def harmonic():
    # Recheck the numerical hypotheses of the 01.N velocity argument, including
    # the first harmonic l2 norm, high frequencies and full second moment.
    r = F(3, 2)
    lower, upper = coupling(r)
    assert lower > F(56134, 10**7) and upper < F(56135, 10**7)
    variance = first = first2 = high = curvature = F(0)
    errors = {w: 0 for w in WIDTHS}
    for i in range(2, 129):
        for j in range(1, i):
            k = abs(nu(i)-nu(j))
            if k == 0 or gcd(i, j) != 1:
                continue
            q = F(i, j)
            c = coupling(q)[1]
            variance += round_up(2*k*k*c*c)
            # D differs from -V by replacing k with sin(pi*k/2).
            # Angular noise has mean cosine c(k)c(l). Bound the cyclic
            # translate error by telescoping across unit shifts.
            l = abs(nu(i, 2)-nu(j, 2))
            sin = (0, 1, 0, -1)[k % 4]
            for w in WIDTHS:
                loss = min(1, (k*k+l*l)*(1-cosine(w+1)))
                diff = (k-sin)**2+max(0, 2*k*sin)*loss
                errors[w] += round_up(2*c*c*diff)
            if q == r:
                continue
            u = round_up(c/lower)
            curvature += k*k*u
            if k == 1:
                first += u
                first2 += u*u
            else:
                high += k*u
        integral.cache_clear()
    peak = F(1, 129**4)/V[0]**3
    e = tail()/lower
    assert first+e < F('.59') and first2+peak*e/lower < F('.1')
    assert high+e/2 < F('.17') and curvature+e < F('.89')
    assert first+high+e < F('.74') and F('.317')**2 > F('.1')
    assert 1-F('.74')**2 > F('.67')**2
    m = F(7, 11)*(1-(F('.317')+F('.17'))**2/F('1.67'))
    assert m > F('.545')
    assert variance+2*peak*tail() < F('0.0000695')
    print('all-mark sine alignment above', float(m))
    # (k+1)^2 <= 4*k^2 for k >= 1
    return lower, {w: sqrt_hi(a+8*peak*tail()) for w, a in errors.items()}


def residue_mass(n=96):
    # L0 counts both directions, L1 chooses one orientation from each odd pair.
    a = b = 0
    rows = []
    for i in range(2, n+1):
        for j in range(1, i):
            if gcd(i, j) != 1:
                continue
            k = (nu(i)-nu(j)) % 4
            if k == 2:
                continue
            low, high = coupling(F(i, j))
            if k == 0:
                a += round_up(2*high)
            else:
                b -= round_up(-low)
        integral.cache_clear()
        if i in (8, 16, 32, 64, n):
            rows.append([i, a+1/(V[0]**3*i*i), b])
    save('masses', 'cutoff L0_upper L1_lower', rows)
    print('class bounds, L0 upper and L1 lower', *[float(x) for x in rows[-1][1:]])
    return rows[-1][1:]


def main():
    lam, errors = harmonic()
    L0, L1 = residue_mass()
    assert L1 > F('.00856') and L0 < F('.00545')
    a, b, c, _ = weights()
    ok = (2*a+b+c+F(1, 10**12))/4
    assert a > F('.4661') and ok < F('.32221')
    # Outgoing, without measuring the frame.
    mu = F(14, 11)*lam
    loss = sqrt_hi((F('.0000695')-mu*mu)/2)
    coeff = mu-loss-F('.51')*F('.0056135')
    assert coeff > F('.0012')
    # L0 also admits this lower bound from the 5/4 pair alone.
    before = (2*coupling(F(5, 4))[0]+L1)*coeff/2
    # The congruence class 1 mod 4 includes high-frequency aliases.
    t = sqrt_hi(F('.1')+(F('.17')/3)**2)
    u = sqrt_hi(1+t*t)
    p = sqrt_hi(F('.5')-F('.545')**2)
    v = sqrt_hi(F('.5'))
    gain = cosine(8)**2 * F('.545')-t*p
    assert gain > 0 and gain-u*v < 0
    # Worst case over L0,L1, including all signs of the convolution terms.
    margin = gain*L1-(u*v-gain)*L0
    after = a*lam*margin/4
    print('residual, gain, margin', float(t), float(gain), float(margin))
    print('current lower bounds: original, matched (unnormalized), conditional')
    print(float(before), float(after), float(after/ok))
    print('obstruction from bare crossing', float(F('.545')/2*(1-F('.4055')**2*F('.253')/2)))
    assert before > F('.00000688') and after > F('.00000046')
    assert after/ok > F('.00000143')
    smooth = []
    for w in WIDTHS:
        rate = (mu-loss-sqrt_hi(F(3, 2))*errors[w])*(2*coupling(F(5, 4))[0]+L1)/2
        # A negative coefficient does not certify any lower bound using
        # the lower mass, so leave that cell blank.
        if rate < 0:
            rate = ''
        print('width', w, 'rms upper', float(errors[w]), 'rate lower', float(rate) if rate else '-')
        if w == 15:
            assert rate > F(".00000587") and errors[w] < F(".002487")
        smooth.append([w, errors[w], rate])
    save('smooth', 'width rms_upper positive_lower', smooth)
    save('current', 'experiment circulation_lower', [
        ['before', before], ['matched', after], ['conditional', after/ok]])


if __name__ == '__main__':
    main()
