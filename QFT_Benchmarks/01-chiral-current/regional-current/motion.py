"""Signed energy flow for a moving cut on one triple, with all marks bounded."""
from bounds import F, V, gcd, coupling, nu, integral, round_up, sqrt_hi, cosine, save
from spectrum import tail
from tracker import Z, log
from bell import weights, mu

PRIMES = (5, 7, 11, 13, 17)
N = 128
WIDTH = 15
sine = (0, 1, 0, -1)
cos = (1, 0, -1, 0)


def enclosures():
    # First and second moments at Haar, summing each inverse pair once.
    # Entries are rounded out at each step, all sums rational.
    acc = {p: [F(0)]*11 for p in PRIMES}
    gap = 1-cosine(WIDTH+1)
    for i in range(2, N+1):
        for j in range(1, i):
            if gcd(i, j) > 1:
                continue
            lo, hi = coupling(F(i, j))
            l, k = [nu(i, z)-nu(j, z) for z in (2, 3)]
            v = 2*hi*hi
            for p in PRIMES:
                t = nu(i, p)-nu(j, p)
                s, u, z, w = sine[k % 4], cos[k % 4], sine[t % 4], cos[t % 4]
                a, b = s*w, u*z
                c, e = F(1+u*w, 2), F(s*z, 2)
                loss = min(1, (k*k+l*l+t*t)*gap)
                delta = (k-a)**2+max(0, 2*k*a)*loss
                terms = (-2*lo*c, 2*hi*c, v*c*c, v*delta, v*a*a, v*b*b,
                         2*hi*abs(e), v*e*e, v*2*k*k*loss, v*t*t, v)
                for idx, term in enumerate(terms):
                    acc[p][idx] += round_up(term)
        integral.cache_clear()
    # Uniform tail: sum lambda <= B and sum lambda^2 <= peak*B.
    B = 1/(V[0]**3*N*N)
    peak = 1/(V[0]**3*(N+1)**4)
    t0, t3 = peak*B, 2*peak*tail()
    # |nu_p|^2 <= log_3(numerator)^2. Use direct integral for p >= 5.
    tp = 2*peak*(log(N)**2+log(N)+F(1, 2))/(2*V[0]**3*N**2)
    # ln(p)>1, sum_{n>N} ln^2(n)/n^3 bounded by integral from N.
    for p, vals in acc.items():
        errs = (0, B, t0, 4*t3, t0, t0, B/2, t0/4, 4*t3, tp, t0)
        yield p, [v+d for v, d in zip(vals, errs)]


def results():
    mean = F(14, 11)*F('.0056134')
    sigma = sqrt_hi(F('.0000695')-mean**2)
    rows = []
    for p, (neg, hi, vc, da, va, vb, e, ve, dv, vp, vg) in enclosures():
        C, sd, A, B = -neg, sqrt_hi(vc), sqrt_hi(va), sqrt_hi(vb)
        rms = sqrt_hi(hi**2+vc)
        main = C*mean-sd*sigma
        noise = rms*(sqrt_hi(da)+B)
        cross = (A+B)*sqrt_hi(e*e+ve)
        circ = (main-noise-cross)/2
        # Use separate lower and upper bounds for the constant coefficient.
        line = (F('.022269')*mean-sqrt_hi(vg)*sigma
                -sqrt_hi(F('.023387')**2+vg)*(sqrt_hi(dv)+sqrt_hi(vp)))
        assert circ > 0 and line > 0
        if p == 7:
            assert circ > F('0.00001310') and line > F('0.00004522')
        rows.append([p, C, hi, sd, sqrt_hi(da), A, B, sqrt_hi(e*e+ve),
                     sqrt_hi(dv), sqrt_hi(vp), sqrt_hi(vg), main, noise, cross, circ, line])
        print(p, 'circulation lower', float(circ), 'unwrapped lower', float(line))
    save('motion', 'prime C_lo C_hi sd_hi deltaA_hi A_hi B_hi E_hi deltaV_hi Vp_hi g_hi main_lo noise_hi cross_hi current_lo unwrapped_lo', rows)


def reports():
    a, b, c, _ = weights()
    e = F(1, 10**12)
    z = a-log(F(3, 2))**2*F(253, 2000)
    kappa = cosine(8)
    eta = cosine(WIDTH+1)**2
    one = (a+kappa*eta*mu*z)/(2*a+b+c+e)
    two = (a*a+kappa*(eta*mu*z)**2)/(2*(a*a+b*c)+e)
    assert one > F('.5290') and two > F('.5375')
    print('one and two copy Bell fidelities exceed', float(one), float(two))
    for p in PRIMES:
        failure = 2/Z[0]*sum(F(1, q**k)+F(1, q**(2*k))
                             for q, k in [(2, 10), (3, 6), (p, 5)])
        if p == 7:
            assert failure < F('.005')
        print(p, 'cyclic success above', float(1-failure))


if __name__ == '__main__':
    reports()
    results()
