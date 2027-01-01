"""Exact rational enclosures and separate numerical tests of both null directions.

Run with OPENBLAS_NUM_THREADS=1 python3 -B checks.py in this directory.
"""
import csv
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "fronts"))
import check_fronts as win

b = Q(3, 2)
M, L2, SS = Q(".027"), Q("2.7e-6"), Q("7.27e-5")
u, v = Q(".40546"), Q(".40547")


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def table(name, fields, rows):
    with open(name+".csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def fmt(x):
    return f"{float(x):.12g}"


def subtract(x, y):
    return (x[0]-y[1], x[1]-y[0])


def constants():
    h, mu, _ = win.mass(b)
    h3, mu3, _ = win.mass(b*b)
    cross, joint, _ = win.mass(b, 1/b)
    joint3 = win.mass(b*b, 1/b**2)[1]
    e1 = subtract(mu, joint)
    e2 = subtract(h, cross)
    e3 = subtract(mu3, joint3)
    lam = tuple(h[i]**2*h3[i] for i in range(2))
    a1, a2, a3 = (Q(12, 25)*e[0] for e in (e1, e2, e3))
    de, dp = e1[0]/3, mu[0]/3
    d2, d3 = 2*e2[0], Q(5, 9)*mu3[0]
    # Absolute bias for the unsliced pair 23. The third density increases by b^2.
    d23 = (2*h[0]-(1+b**(-2))*cross[1])*mu3[0]
    lo, hi = win.log_box(2, 3)
    require(u < Q(lo, win.D) < Q(hi, win.D) < v, "log b")
    require(a1 > Q(".15776") and a2 > Q(".11162") and a3 > Q(".05578"), "amplitudes")
    return lam[0], a1, a2, a3, de, dp, d2, d3, d23


lam, a1, a2, a3, de, dp, d2, d3, d23 = constants()


def weights():
    """Symmetric coefficient sum, b coefficient of the square and sum of squares."""
    weights = {}
    rows = []
    V = win.V[0]
    for n in range(2, 33):
        for d in range(1, n):
            if gcd(n, d) == 1:
                r = Q(n, d)
                value = win.mass(r)[0][1]**2 * win.mass(r*r)[0][1]
                weights[r] = weights[1/r] = value
        if n not in (3, 4, 8, 12, 16, 24, 32):
            continue
        wsum = sum(weights.values())
        ss = sum(x*x for x in weights.values())
        pairs = sum(x*weights.get(b/r, 0) for r, x in weights.items())
        mass = wsum+1/(V**3*n**2)
        largest = 1/(V**3*(n+1)**4)
        envelope = ss+mass*largest
        pair_cap = pairs+2*mass*largest
        rows.append([n, len(weights)]+[fmt(x) for x in (mass, ss, envelope, pairs, pair_cap)])
    require(len(weights) == 646 and mass < M and envelope < SS and pair_cap < L2,
            ("signed weights", float(mass), float(envelope), float(pair_cap)))
    table("convolution", "height signed mass_cap square_part square_cap pair_part pair_cap", rows)
    print("All positive-rational cutoffs containing b: M < .027, sum of squares < 7.27e-5, b-pair sum < 2.7e-6.")


def R(t):
    """Bound per orientation, after removal of the one-insertion term."""
    require(0 <= t and M*t < 2, "majorant range")
    return 2*L2*t**2+Q(4, 3)*SS*M*t**3/(1-M*t/2)


def ratio(t):
    return R(t)/(lam*t) if t else Q(0)


def sinc_low(t):
    return 1-(v*t)**2/24


def sin_low(k):
    # For k log b in [0, pi/2] use the alternating series at the lower endpoint.
    require(0 <= k and k*v < Q("1.57"), "sine monotonicity")
    x = k*u
    return x-x**3/6+x**5/120-x**7/5040


def cos_low(k):
    require(0 <= k and k*v < Q("1.57"), "cosine monotonicity")
    x = k*v
    return 1-x*x/2+x**4/24-x**6/720


def err(t, s, denominator1, denominator2):
    x, y = ratio(t)/denominator1, ratio(s)/denominator2
    return x+y+x*y


def H(t):
    x = 2*M*t
    return x*x/2/(1-x/3)


def slice_bounds(t, s):
    # Writer propagated by -t, read by s. All rows are absolute lower estimates.
    h, k = H(t), H(s)
    one = de*sin_low(t+s)/8-(h+k+h*k)/4
    sine = sin_low(Q(3,2)*(t+s))
    scale = sinc_low(t)*sinc_low(s)*sine - err(t, s, de, dp)
    two = d2*(lam*a3)**2*de*dp*t*s*scale/8
    three = d3*(lam*a2)**2*de*dp*t*s*scale/8
    both = d23*lam**2*de*dp*t*s*scale/8
    return one, two, three, both


def slices():
    rows = []
    for t, s in [(Q(x), Q(x)) for x in (".002", ".01", ".05", ".1", ".25", ".5", ".75", "1")]+[
            (Q(1, 2), Q(3, 2)), (Q(3, 2), Q(1, 2))]:
        values = slice_bounds(t, s)
        require(min(values) > 0, "three records")
        rows.append([fmt(a) for a in (t, s, *values)])
    table("slices", "past future first second third joint23", rows)
    # For t,s in (0,1], compare with t+s and ts(t+s) respectively.
    r = ratio(Q(1))
    f1 = de*sin_low(2)/16-H(1)*(1+H(1)/2)/4
    factor = sinc_low(1)**2*sin_low(3)/2 - r/de-r**2/(2*de*dp)
    f2 = d2*(lam*a3)**2*de*dp*factor/8
    f3 = d3*(lam*a2)**2*de*dp*factor/8
    print("Uniform coefficients for the three commutators:", *(fmt(f) for f in (f1, f2, f3)))
    require(f1>Q(".0044") and f2>Q("3.6e-11") and f3>Q("2e-11"), "uniform slices")
    one, two, three, both = slice_bounds(Q(1), Q(1))
    require(one>Q(".009") and two>Q("7.5e-11") and three>Q("4.2e-11") and both>Q("3e-9"), "unit legs")
    print("Unit legs: absolute commutator means above .009, 7.5e-11, 4.2e-11, 3e-9.")


def echo():
    # Earliest edges in the middle record. nu(F)-nu(E) >= 2*tau(E)-tau(PQ).
    lower_edge = d2-win.mass(b, 1/b)[0][1]
    require(lower_edge > Q(".4012"), "shifted middle mass")
    rows = []
    for t in map(Q, (".002", ".01", ".05", ".1", ".25", ".5", "1", "1.5", "2", "2.5", "3")):
        common = lam**2*a1*a3**2*dp*t*t
        envelope = sinc_low(t)**2
        unchanged = common*d2*(envelope*cos_low(t)-err(t,t,d2,dp))
        odd = common*lower_edge*(envelope*sin_low(t)-err(t,t,lower_edge,dp))
        clock = common*d2*(envelope*sin_low(t)-err(t,t,d2,dp))
        rows.append([fmt(x) for x in (t,unchanged,odd,2*odd,clock,sin_low(1)*clock)])
        if t == 1:
            require(unchanged > Q("8.6e-10") and odd > Q("3e-10"), "unit-time reply")
    table("return", "duration minus_original odd_part two_phase_difference modular_odd unit_shift_min", rows)
    for eta in (Q(".25"), Q(".5"), Q(".75"), Q("1")):
        r = ratio(Q(1))
        require(err(eta, eta, lower_edge, dp) <= eta*err(1, 1, lower_edge, dp), "error scaling")
    q = lam**2*a1*a3**2*dp
    sign = q*d2*(sinc_low(1)**2*cos_low(1)-err(1,1,d2,dp))
    derivative = q*lower_edge*(sinc_low(1)**2*sin_low(1)-err(1,1,lower_edge,dp))
    clock_floor = q*d2*(sinc_low(1)**2*sin_low(1)-err(1,1,d2,dp))
    require(clock_floor>Q("3.6e-10") and clock_floor*sin_low(1)>Q("1.4e-10"), "phase probes")
    print("Odd part at quadrature and at a unit modular shift, per cubic duration:", fmt(clock_floor), fmt(clock_floor*sin_low(1)))
    print("For equal legs up to one, floors divided by t^2 and t^3:", fmt(sign), fmt(derivative))
    require(sign > Q("8.6e-10") and derivative > Q("3e-10"), "short-time bounds")


def graph_check():
    """Use several overlapping paths. Matrix weights are for this example only."""
    import numpy as np
    from scipy.linalg import expm

    labels = tuple(map(Q, ("1", "3/2", "9/4", "27/8", "2", "3")))
    n = len(labels)
    I = np.eye(n)
    b = Q(3, 2)
    marks = sorted({a/d for a in labels for d in labels if a > d})

    def shift(r):
        return np.array([[float(y == r*x) for x in labels] for y in labels])

    def weight(r):
        return (shift(r).sum()/n)**3

    def product(a, y, z):
        return np.kron(a, np.kron(y, z))

    def state(power):
        p = np.array([float(x**(-power)) for x in labels])
        return np.diag(p/p.sum())

    def norm(x):
        return np.linalg.norm(x, 2)

    X, Y, Z = [state(i) for i in (1, 0, 2)]
    w = shift(b)
    p = w.T@w
    q = w@w.T
    e = p@(I-q)
    T = w@e
    f = T@T.T
    H = w@f
    C = (w+w.T)/4
    require(norm(H) == 1 and norm(H@H) == 0, "second step")
    # The third arm labels are squared, so its b^(-2) arrow has matrix w.T.
    G = sum(weight(r)*product(shift(r), shift(r), shift(r).T) for r in marks)
    G += G.T.copy()
    K = np.diag(np.log(np.diag(product(X, Y, Z))))
    R = np.diag(-np.log(np.array(labels, dtype=float)))
    require(norm(K@G-G@K+product(R, I, I)@G-G@product(R, I, I)) < 1e-13,
          "modular detuning")

    def prepare(r, sign):
        A = 0.6*e + sign*0.8*T
        return A@r@A.T+(I-e)@r@(I-e)

    bias = w@Y@w.T+(I-p)@Y@(I-p)
    third = prepare(Z, 1)
    delta = prepare(X, 1)-prepare(X, -1)
    a1 = 0.48*np.trace(X@e)
    a3 = 0.48*np.trace(Z@e)
    D1 = np.trace(X@(p-q))
    D2 = np.trace(bias@(p-q))
    de = np.trace(X@(e-f))
    other = prepare(Y, 1)

    def slices(op):
        m = op.reshape((n,)*6)
        # The last three columns are unsliced pairs 23, 12 and 13.
        return (np.einsum('eb,fc,abcdef->ad', Y, Z, m),
                np.einsum('da,fc,abcdef->be', X, third, m),
                np.einsum('da,eb,abcdef->cf', X, other, m),
                np.einsum('da,abcdef->bcef', X, m).reshape(n*n,n*n),
                np.einsum('fc,abcdef->abde', Z, m).reshape(n*n,n*n),
                np.einsum('eb,abcdef->acdf', Y, m).reshape(n*n,n*n))

    states = (X,bias,Z,np.kron(bias,Z),np.kron(X,Y),np.kron(X,Z))

    def brackets(a, b, state):
        return np.trace(1j*state@(a@b-b@a)).real

    def leading(D, at, scale, directed):
        omega = np.log(float(b))
        z = np.exp(1.5j*omega*at)*np.sinc(at*omega/(2*np.pi))
        return (-1j*weight(b)*scale*D*at/4)*(z*directed-z.conjugate()*directed.T)

    rows = []
    clock_rows = []
    for t in (.002, .01, .05, .25, .5, 1., 2., 3.):
        u = expm(1j*t*(K+G))
        inv = u.conj().T
        writers = slices(inv@product((T+T.T)/4,I,I)@u)
        reads = slices(u@product(C,I,I)@inv)
        means = [brackets(x,y,st) for x,y,st in zip(writers,reads,states)]
        for j, scale, op in [(1, a3, w), (2, .48*np.trace(Y@e), w.T)]:
            require(norm(reads[j]*(1-w-w.T)) < 1e-13, "read grades")
            require(norm(writers[j]*(1-w-w.T)) < 1e-13, "write grades")
            if t == .002:
                require(norm(reads[j]/t-leading(D1,t,scale,op)/t)<1e-6, "read first term")
                require(norm(writers[j]/t-leading(de,-t,scale,op)/t)<1e-6, "writer first term")
        result = inv@product(delta,bias,third)@u
        middle = np.einsum('abcaec->be',result.reshape((n,)*6))

        def pulse(theta):
            phase = np.diag(np.exp(1j*theta*np.diag(e)))
            out = phase@middle@phase.conj().T
            forward = inv@product(X,out,third)@u
            full = np.trace(product(C,I,I)@forward).real
            require(abs(full-np.trace(reads[1]@out))<1e-13, "forward vs return")
            return full

        plain = pulse(0)
        odd = (pulse(np.pi/2)-pulse(-np.pi/2))/2
        require(abs(odd-brackets(middle,reads[1],e))<1e-14, "odd commutator")
        require(abs((pulse(.71)-pulse(-.71))/2-odd*np.sin(.71))<1e-14, "one sine")

        def clock(u1, u2, early3, late3, binary=False):
            def turn(density, amount):
                diagonal = np.exp(1j*amount*np.diag(e if binary else R))
                return diagonal[:,None]*density*diagonal.conj()[None,:]

            # Third record has twice the log weight, but the same 0/1 projection.
            factor = 1 if binary else 2
            stated = product(turn(delta,u1),bias,turn(third,factor*early3))
            first = inv@stated@u
            kept = np.einsum('abcaec->be',first.reshape((n,)*6))
            final = inv@product(X,turn(kept,u2),turn(third,factor*late3))@u
            return np.trace(product(C,I,I)@final).real

        omega = np.log(1.5)
        quadrature = clock(0,np.pi/(2*omega),0,0)
        require(abs(quadrature-2*np.trace((reads[1]*w)@middle).imag*(-1))<1.e-13,
                "signed orientation")
        for shifts, weight in [((1,0,0,0),-1),((0,0,1,0),1),((0,0,0,1),-1)]:
            value = clock(*shifts,binary=True)
            want = plain*np.cos(1.)+weight*quadrature*np.sin(1.)
            require(abs(value-want)<1e-13, "two-valued launch phase")
        for shifts in [(1.,0,0,0),(0,1.,0,0),(0,0,1.,0),(0,0,0,1.),
                       (1.,1.,0,0),(0,0,.8,.8),(.3,-.4,.1,-.51)]:
            phase = omega*np.dot(shifts,[-1,1,2,-2])
            plus = clock(*shifts)
            minus = clock(*(-a for a in shifts))
            even, response = (plus+minus)/2, (plus-minus)/2
            require(abs(even-plain*np.cos(phase))<1e-13 and
                    abs(response-quadrature*np.sin(phase))<1e-13, "clock phase law")
            clock_rows.append([fmt(z) for z in (t,*shifts,phase,even,response,quadrature)])
        if t <= 1:
            require(means[0]>0 and means[1]<0 and means[2]<0 and means[3]<0 and min(means[4:])>0 and odd>0 and plain<0, "directions")
        for x,y,st,m in zip(writers,reads,states,means):
            def prob(a):
                require(norm(a)<=1+1e-13,"an effect")
                return np.trace(st@a.conj().T@a).real
            require(abs(prob(x+1j*y)-prob(x-1j*y)-2*m)<1e-13,"binary commutator")
        rows.append([fmt(x) for x in (t, *means, plain, odd, odd/t**3)])
    table("graph", "duration first second third joint23 joint12 joint13 original odd cubic", rows)
    table("clock","duration first middle third_in third_reload phase even odd quadrature",clock_rows)
    print("All four modular phase weights, two null responses and a joint shift verified.")
    print("216-state model: signs, two grades, two-phase identity and direct density calculation checked.")


def placements():
    import numpy as np
    # Common-time observables on the first arm tested after rotating one of two tags.
    # These lower bounds use the actual window. The following six-dimensional
    # calculation verifies the block identities on a separate finite model.
    qlow = a1*cos_low(1)/4-H(1)/2
    lower = de*sin_low(2)/16-(2*H(1)+H(1)**2)/4
    require(qlow>Q(".035") and lower>Q(".004") and
            2*qlow**2>Q(".00245"), "tag bounds")
    e = np.diag([1.,0,0,1,0,0])
    w = np.eye(6,k=-1)
    w[3,2] = 0
    T = w@e
    I = np.eye(2)
    z = np.diag([1.,-1.])
    x = np.array([[0., 1.], [1.,0.]])
    free = np.exp(1j*np.log(1.5))
    early = (free*T+free.conjugate()*T.T)/4
    late = (free.conjugate()*w+free*w.T)/4
    rows = []
    for theta in [0, 1, .25, .01, .0001]:
        rotated = np.cos(theta)*z+np.sin(theta)*x
        U = np.kron(np.eye(6)-T@T.T,I)
        for i, ctrl in [(1,z),(4,rotated)]:
            U[2*i:2*i+2,2*i:2*i+2] = ctrl
        def image(op):
            return U@np.kron(op,I)@U
        require(np.linalg.norm(U@U-np.eye(12))<1e-13,"unitary tag")
        require(np.linalg.norm(image(early@late)-image(early)@image(late))<1e-13,
                "same logical products")
        def slice_at(test, j):
            h = np.zeros(6)
            h[j], h[j+1] = .6, .8
            return np.einsum("a,c,abcd->bd", h,h,image(test).reshape(6,2,6,2))
        a, d = slice_at(early,0),slice_at(late,3)
        scale = .24*free.real
        require(np.linalg.norm(a-scale*z)+np.linalg.norm(d-scale*rotated)<1e-13,
                "two control slices")
        comm = np.linalg.norm(a@d-d@a, 2)
        require(abs(comm-2*scale**2*abs(np.sin(theta)))<1e-13,"sine law")
        rows.append([fmt(y) for y in (theta, lower, 2*float(qlow)**2*np.sin(theta),
                                     min(2.,8*theta),comm)])
    table("tags","angle first_floor other_floor other_cap finite_pair", rows)
    print("Fixed internal statistics, variable second-line slices: checked both tag controls.")


def reciprocal():
    """Opposite null intervals on the same massive sector. No finite-graph data."""
    import numpy as np
    from math import exp, log, pi, sqrt
    from scipy.special import j0, y0, kv, spherical_jn
    from scipy.integrate import quad
    from numpy.polynomial.legendre import leggauss

    # Normalized polynomial current f=2x(1-x) on (0,1).
    # Its Fourier transform is 2*exp(ip/2)*j1(p/2)/p.
    def abs_ft(p):
        return 2*spherical_jn(1,p/2)/p
    for p in (.01, 1., 3., 20.):
        value = quad(lambda x:2*x*(1-x)*np.cos((x-.5)*p),0,1)[0]
        require(abs(value-abs_ft(p))<1e-13, "polynomial transform")
    # Integral to 2A with the exact Bessel boundary term.
    A = 60.
    n2 = quad(lambda p:p*abs_ft(p)**2, 0, 2*A, limit=200)[0]
    require(abs(n2+spherical_jn(0,A)**2+spherical_jn(1,A)**2-1)<1e-12, "unit norm")
    for z in [1.,.25,.01,.001,.0001,1.e-6]:
        ans = 2*kv(0,2j*sqrt(z))
        require(abs(ans+pi*y0(2*sqrt(z))+1j*pi*j0(2*sqrt(z)))<1.e-13,"imaginary sign")
        series = 0j
        term = 1.
        harm = 0.
        for n in range(24):
            series += term*(2*harm-2*np.euler_gamma-log(z)-1j*pi)
            harm += 1/(n+1)
            term *= -z/((n+1)**2)
        require(abs(ans-series)<1e-13, "separable coefficients")
    x,w = leggauss(90)
    x,w = (x+1)/2, w/2
    weights = w*2*x*(1-x)
    cells = np.outer(x,x)
    rows = []
    for width in (1.,.5,.25,.125,.0625,.03125,.015625,.0078125,.00390625,.001953125):
        r = width**2
        bessel = j0(2*np.sqrt(r*cells))
        direct = pi*r*weights@bessel@weights
        # Moment reproduced by the tail on (0,width), kappa=1.
        slope = -width*(bessel@weights)
        require(np.max(np.abs(slope)) <= 2*width/pi, "local tail slope")
        require(abs(pi*width*(weights@slope)+direct)<1e-13*r, "local tail phase")
        series = 0.
        term = 1.
        for n in range(25):
            series += term*(6/((n+2)*(n+3)))**2
            term *= -r/((n+1)**2)
        sig = pi*r*series/9
        require(abs(direct-sig)<1.e-13*r and 1-r/4<=series<=1, "two kernel integrals")
        rho = 4*r*exp(r)*(abs(log(r))+8+2*r)/pi**2
        imag = 4*r*exp(r)/pi
        z = exp(2)*rho
        # Use sharper first-order factor from the sandwich derivative.
        cap = min(2.,2*imag*(1+exp(2)*((1-z)**(-2)-1))) if z<1 else 2.
        alpha = 9/(4*r)
        contrast = lambda a:exp(-.5)*np.sin(2*a*sig)
        energy = alpha**2*4*pi/(3*width)
        require(abs(contrast(alpha)-exp(-.5)*np.sin(pi*series/2))<1e-14, "amplified pulse")
        require(abs(energy*width**5-27*pi/4)<1.e-13, "inverse fifth power")
        # Exact vacuum commutator for the normalized Weyl pair.
        re = -pi*r*weights@y0(2*np.sqrt(r*cells))@weights
        vac = 2*exp(-1-re)*np.sin(sig)
        require(0<vac<=cap and abs(contrast(1.))<2*imag*exp(-.5), "vacuum bound")
        # Any deterministic local writer, normalized Weyl effect, target 1/2.
        energy_floor = max(0, .5/(2*sqrt(8/pi)*r)-1)**2/width
        require(contrast(alpha)>.5 and energy>energy_floor, "energy floor")
        rows.append([fmt(l) for l in (width,r,rho,cap,vac,contrast(1.),alpha,contrast(alpha),energy,energy_floor)])
    table("reciprocal","width area norm_cap vacuum_bound vacuum_pair unit_signal amplitude scaled_signal energy energy_floor_half",rows)
    print("Reciprocal field: Bessel signs, separable kernel, local tail, normalization and energy bounds checked.")


def precision():
    """Illustrative simultaneous Hoeffding guarantees, not optimal sample costs."""
    from math import ceil, log
    rows = []
    for c in (.01, .001, 1.e-6, 3.e-10, 1.4e-10):
        # Four probabilities each within c/4 imply half-difference error <= c/2.
        n = ceil(8*log(8/.05)/c**2)
        rows.append([fmt(c),fmt(n),fmt(4*n)])
    table("precision","certified_floor shots_per_setting shots_total", rows)
    # Trace-square estimate for any of the phase probes, cf. record-region p. 10.
    N = win.N
    mass = sum(Q(1, win.lc[j]) for j in range(1, N+1))+Q(N+3, 2**N)
    density = 16*(win.V[1]*mass/win.Z[0]**2)**2
    omitted = 1/(b**11*win.lc[int(b**11)]*win.V[0])
    # Two signs, then a half difference of two settings.
    require(density<Q("21.087") and 4*density**2*omitted/8 < Q("7.28e-19")**2,
            "uniform phase truncation")
    print("Eleven reader transitions keep the odd response within 7.28e-19.")
    print("Four-setting confidence budgets computed at 95 percent for independent trials.")


if __name__ == "__main__":
    weights()
    slices()
    echo()
    graph_check()
    placements()
    reciprocal()
    precision()
