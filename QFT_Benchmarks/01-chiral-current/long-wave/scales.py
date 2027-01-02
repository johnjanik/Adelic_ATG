"""Finite-scale consequences of the all-mark inequalities. Directed arithmetic."""
from cone import V, F, log, save, coupling, sqrt_hi, tail


def readings():
    # 01.P unwrapped lower bound on the 42-bit averaged state.
    B, upper, speed, A = map(F, ('.00004522', '.023387', '.02066', '.012528'))
    t = F(20)
    low = t*B/upper-(t*speed)**3/6
    rows = []
    for m in (32, 64, 128, 256, 512, 1024, 4096):
        eps = 2*F(355, 113)/m
        rows.append([m, t*A*eps, low-t*A*eps])
    print('limiting imaginary response above', float(low))
    print('M=256 response above', float(rows[3][-1]))
    assert low > F('.026') and rows[3][-1] > F('.020')
    save('response', 'period phase_error_hi imag_response_lo', rows)
    # The active sine pointers shift both theta_2 and theta_3.
    lam, upper_lam = coupling(F(3, 2))
    floor = 2*lam*((1-sqrt_hi(2+sqrt_hi(2))/2)/2)
    print('floor in the outgoing convolution channel', float(floor))
    assert floor > F('.000427')
    # Hessian and total-strength preserving four-weight change.
    change = F('.000006')
    assert min(coupling(F(2))[0], 4*coupling(F(9, 4))[0]) > change
    lower_sine = F('.01715')/(2*upper_lam)-F('.74')
    assert lower_sine > F('.78')
    delta = 2*change*F('.78')*(1-sqrt_hi(1-F('.78')**2))
    print('strict speed increase above', float(delta))
    assert delta > F('.00000349')


def locality():
    rows = []
    L = F('.023387')
    for n in (64, 128, 256, 512, 1024, 4096, 16384):
        mass = 1/(V[0]**3*n*n)
        moment = min(2*(tail(3, 1, n)+tail(7, 1, n)), 2*mass*(log(n)+F(1, 2)))
        rad = sum(p**j <= n for p in (3, 7) for j in range(1, 20))
        err = 2*mass+2*L*20*moment
        rows.append([n, rad, mass, moment, err])
    save('locality', 'cutoff cell_radius mass_hi moment_hi energy_error_hi', rows)
    print('fixed cutoff 4096, t<=20 smooth-energy error below', float(rows[-2][-1]))


def counts():
    # Conditional Laplace bound with z=7/10 per retained prime.
    # Require E*P^3/c <= 0.1 * number of retained primes.
    c = F(63, 2048)/V[1]**3/10
    assert F(1, 2)*(1+1/F('2.7')) < F('.7')
    assert log(F(10, 7), 0) > F('.35')
    Pmax = 65536
    prime = bytearray([1])*(Pmax+1)
    for p in range(2, 257):
        if prime[p]:
            prime[p*p::p] = bytes((Pmax-p*p)//p+1)
    rows = []
    for P in (64, 256, 1024, 4096, 16384, Pmax):
        m = sum(prime[5:P+1])
        E = F(m, 10)*c/P**3
        # Conditional probability <= exp(-m/4).
        digits = int(F(m, 4)/log(10))
        rows.append([P, m, E, digits])
    save('rarity', 'P retained_primes energy_cutoff decimal_exponent', rows)
    print('low-energy example P=4096: E and guaranteed exponent', float(rows[3][2]), rows[3][3])


if __name__ == '__main__':
    readings()
    locality()
    counts()
