"""Sanity checks for the paired modular calculation. Analytic proofs are in the note."""
import csv
from fractions import Fraction as Q
from math import cos, exp, hypot, isclose, log, pi, sin, sqrt
from random import Random

import numpy as np
from scipy.integrate import quad


def close(actual, wanted, eps=1.e-11):
    if not isclose(actual, wanted, rel_tol=eps, abs_tol=eps):
        raise ArithmeticError((actual, wanted))


def write(name, headers, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf8') as f:
        table = csv.writer(f, lineterminator='\n')
        table.writerow(headers.split())
        table.writerows(rows)


def reflection():
    # Log momentum y. Under the Fourier convention exp(iky),
    # F(k) -> exp(-ik log kappa) F(-k) reflects y about log(kappa)/2.
    F = lambda k: np.exp(-.25*(k-.2)**2)*(1+.4j*k)
    k = np.linspace(-18.,18.,4097)
    fourier = lambda f,y: np.trapezoid(np.exp(1j*k*y)*f, k)/sqrt(2*pi)
    for kappa in [1.,4.,7/3]:
        c = log(kappa)
        for y in [-1.3,-.5,0.,.9,1.8]:
            actual = fourier(np.exp(-1j*k*c)*F(-k),y)
            close(abs(actual-fourier(F(k),c-y)),0)
            p = exp(y)
            close(kappa/(kappa/p), p)
            # The modular group translates y by -2 pi t.
            for t in (-.3, .07):
                close(kappa/exp(y-2*pi*t), exp(2*pi*t)*kappa/p)
    # A full Fock-space inverse would not add across particles.
    close(sum(1/p for p in [1,2]),1.5)
    print("Mellin reversal, reciprocal involutions and boost weights passed")
    # Twisting the second inclusion by u(k) preserves the Tomita real space.
    # A nonconstant shift ratio prevents its generator from being a/p.
    u = lambda k: np.exp(1j*np.sin(k))
    close(np.max(abs(u(-k)-u(k).conj())),0)
    ratio = lambda k: u(k)*u(k+pi/2).conj()
    close(abs(ratio(0)-ratio(pi)),2*sin(1))
    print("Odd phase preserves conjugation and has nonconstant reverse-shift ratio")


def recover():
    # Evaluate on the joint translation spectrum, including sums of particles.
    r = Random(81435)
    for _ in range(500):
        n = r.randrange(1,6)
        ps = [exp(r.uniform(-2.,2.)) for _ in range(n)]
        pp = sum(ps)
        pm = sum(r.choice([1.,4.])/p for p in ps)
        l, s = exp(r.uniform(-2,2)), exp(r.uniform(-2,2))
        z = exp(r.uniform(.2,1.8))
        c0 = l*pp+s*pm
        ct = l*pp/z+s*pm*z
        close((z*c0-ct)/(z-1/z),l*pp)
        close((ct-c0/z)/(z-1/z),s*pm)
        R = sqrt(l*s)
        eta = .5*log(l/s)
        E = exp(eta)*pp+exp(-eta)*pm
        close(E*R,c0)
        close(l*exp(-eta),s*exp(eta))
        if E+1.e-10 < 2*sqrt(pp*pm):
            raise ArithmeticError("Frame energy below invariant of mean momentum")
        # A passive coordinate boost leaves the weighted pairing unchanged.
        a = exp(r.uniform(-3,3))
        close((l/a)*(pp*a)+(s*a)*(pm/a),c0)
    print("500 multi-particle tests of the two-weight recovery and balanced frame passed")


def integr(f,a,b):
    return quad(f,a,b,epsabs=1.e-12,epsrel=1.e-12)[0]


def pulse():
    # Symmetric profile on (-1/2,1/2) and a transverse unit disk.
    c = sqrt(105/(2*pi))
    f = lambda x: c*(.25-x*x)**2
    df = lambda x: -4*c*x*(.25-x*x)
    E = pi*integr(lambda x: df(x)**2,-.5,.5)
    V = pi*integr(lambda x: f(x)**2,-.5,.5)
    close(E,1)
    close(V,1/12)
    g = lambda r: sqrt(5/pi)*(1-r*r)**2
    dg = lambda r: -4*sqrt(5/pi)*r*(1-r*r)
    norm = 2*pi*integr(lambda r: r*g(r)**2,0,1)
    grad = 2*pi*integr(lambda r: r*dg(r)**2,0,1)
    close(norm,1)
    close(grad,20/3)
    print(f"Null moments {E:.10f}, {V:.10f}. Disk norm squared {norm:.10f}, gradient cost {grad:.10f}.")
    for kappa, expected in [(1,13/12),(4,4/3)]:
        close(E+kappa*V,expected)
    for mass2,expected in [(124/3,2),(268/3,3)]:
        close(E+V*(mass2+grad)/4,expected)
    print("Same original pulse at two channel scales and two bulk masses passed")


def spectral_test():
    # A null rotation gives a quadratic in the translation operators.
    r = Random(14732)
    for _ in range(500):
        p = exp(r.uniform(-3,3))
        k = np.array([r.uniform(-2,2),r.uniform(-2,2)])
        a = np.array([r.uniform(-2,2),r.uniform(-2,2)])
        mass2 = r.uniform(0,15)
        q = (mass2+k@k)/(4*p)
        q1 = q+k@a/2+p*(a@a)/4
        k1 = k+p*a
        close(4*p*q1-k1@k1,mass2)
        # Length of the inverse image of a band under the scalar quadratic.
        # Subtract its minimum and centre s at the turning point.
        width = exp(r.uniform(-5,2))
        centre = r.uniform(-3,8)*width
        length = 2*(sqrt(max(0,centre+width))-sqrt(max(0,centre-width)))/p
        upper = 2*sqrt(2*width)/p
        if length>upper+1.e-10:
            raise ArithmeticError("Rotation residence time")
    print("500 null rotations preserve the four-dimensional mass shell")
    print("500 finite-band rotation residence times obey the analytic inequality")


def registration():
    # A real time-zero field kick in a unit three-ball.
    # 4 pi integral r^2 (1-r^2)^4 dr = 512 pi / 3465.
    raw = sum(Q(c,2*j+3) for j,c in enumerate((1,-4,6,-4,1)))
    C2 = 1/(float(raw)*pi)
    one = .5*4*pi*integr(lambda r: C2*r*r*(1-r*r)**4,0,1)
    close(one,2)
    print(f"Three-ball normalization C^2 pi = {1/raw}. Energy per kick {one:.10f}.")
    rows = []
    for L in [0,1,2,4,8,20,100]:
        # Two extremal points force the lower bound via arbitrarily small probes.
        R = 1+L/2
        close((L+1-(-1))/2, R)
        for theta in np.linspace(0,2*pi,401):
            # n_y = cos(theta), find the more exposed ball in direction n.
            h = 1+max(0,L*cos(theta))
            close(h-L/2*cos(theta),1+L/2*abs(cos(theta)))
            for center in [0,L]:
                if hypot(center-L/2+cos(theta),sin(theta)) > R+1.e-11:
                    raise ArithmeticError("Enclosure")
        E = 2*one
        delta = 2*pi*L*one
        close(delta/(2*pi*one),L)
        rows.append([L,f"{E:.2f}",f"{R:.2f}",f"{2*pi*E/log(2):.8f}",
                     f"{2*pi*R*E/log(2):.8f}",f"{delta/(2*pi):.2f}"])
    write("registration","offset energy min_radius longitudinal_bits sphere_bits transverse_K_over_2pi",rows)
    print("Exact enclosing ball and transverse clock checks passed")


if __name__ == "__main__":
    reflection()
    recover()
    pulse()
    spectral_test()
    registration()
