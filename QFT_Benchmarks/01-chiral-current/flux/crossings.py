"""Stationary positions, finite replicated gaps, and change of reference (nats)."""
import csv
from math import exp, fsum, lgamma, log, log1p, pi, lcm
from scipy.integrate import quad

# Beyond J=80, the entire omitted log-volume is <4/(J 2**J).
J = 80
intervals = []
L = 1
for j in range(1, J):
    L = lcm(L, j)
    intervals.append((log(j), log(j+1), L))


def integral(fun, hi=100.0):
    return fsum(quad(fun, x, min(y, hi), epsabs=1e-14, epsrel=1e-13)[0]/m
                for x, y, m in intervals if x < hi)


Z = integral(lambda k: 1)
V = integral(lambda k: exp(-k))
c = log(Z/V)
F0 = c-integral(lambda k: k*exp(-k))/V


def rate(eta):
    # At eta=0 use the continuous extension for the conditional law.
    z = integral(lambda k: exp(-eta*k))
    mean = integral(lambda k: k*exp(-eta*k))/z
    second = integral(lambda k: k*k*exp(-eta*k))/z
    price = log(Z/z)-eta*mean
    tau_error = log(V/z)+(1-eta)*mean
    return [eta, eta*z, eta**2*z, price, eta**2*z*price, tau_error, eta*(second-mean**2)]


def kl_gap(n, m):
    # Joint spacing likelihood relative to m independent exponential gaps.
    return fsum([lgamma(n+1), -lgamma(n-m+1), -m*log(n), n*m/(n+1),
                 -(n-m)*fsum(1/j for j in range(n-m+1, n+1))])


def finite(n):
    # N points in [0,N]. One internal gap has density (1-k/N)^(N-1).
    def f(k):
        return exp((n-1)*log1p(-k/n))
    p = integral(f, n)
    change = (n-1)/n*integral(lambda k: (c-k)*f(k), n)
    dg = kl_gap(n, n-1)
    lower = max(0., change)
    upper = change+dg/n
    assert lower <= upper and 0 < p < 1
    return [n, p, dg, dg/n, change, lower, upper]


def save(name, cols, rows):
    with open(name+'.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(cols.split())
        for row in rows:
            w.writerow([f'{x:.13g}' for x in row])


if __name__ == '__main__':
    print('Z V F0 V*F0', Z, V, F0, V*F0)
    assert abs(F0-.056313311389499) < 1e-14
    assert abs(integral(lambda k: 1, .6)-.6) < 1e-14
    assert abs(rate(1)[5]) < 1e-15
    for k in (.125, .25, .5, 1, 2, 4):
        x = rate(k)
        print('density', *[f'{y:.10g}' for y in x])
        step = 1e-5
        assert abs((rate(k+step)[3]-rate(k-step)[3])/(2*step)-x[-1]) < 1e-9
    for n in [2, 3, 8, 16, 32, 128]:
        for m in {1, n//2, n-1}:
            # Independent beta-density check by integrating the log-likelihood.
            a = lgamma(n+1)-lgamma(n-m+1)-m*log(n)
            b = lgamma(n+1)-lgamma(m)-lgamma(n-m+1)
            def test(t):
                density = exp(b+(m-1)*log(t)+(n-m)*log1p(-t))
                return density*(a+(n-m)*log1p(-t)+n*t)
            assert abs(quad(test, 0, 1, epsabs=1e-11, epsrel=1e-11)[0]-kl_gap(n, m)) < 1e-9
    vals = [finite(2**i) for i in range(1, 21)]
    for row in vals[3::4]:
        print('replicas', *[f'{y:.10g}' for y in row])
    assert abs(vals[-1][4]-V*F0) < 1e-6
    assert abs(vals[-1][2]-(log(2*pi*vals[-1][0])/2-1-.5772156649)) < 1e-5
    save('gaps', 'N success joint_gap_KL upper_KL_per_replica change_per_replica lower_psi upper_psi', vals)
    save('density', 'eta success throughput D_psi apparent_flux D_tau D_psi_slope',
         [rate(i/50) for i in range(201)])
