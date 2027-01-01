"""Coherent transitions at two modular cuts. Run with python3 -B checks.py.

Arithmetic bounds use rational enclosures. Finite matrices and sampling scales
are diagnostics. Run with the adjacent fronts directory and NumPy available.
"""
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "fronts"))
import check_fronts as win


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def table(name, columns, rows):
    with open(name+".csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


def fmt(x):
    return f"{float(x):.12g}"


def log_bounds(a, d):
    x, y = win.log_box(d, a)
    return Q(x, win.D), Q(y, win.D)


def product(x, y):
    return x[0]*y[0], x[1]*y[1]


def quotient(x, y):
    return x[0]/y[1], x[1]/y[0]


def variance(x):
    require(0<x[0]<=x[1]<Q(1,2), "probability")
    return tuple(a*(1-a) for a in x)


def pi_interval():
    # Machin's formula with alternating one-term enclosures.
    def atan(d):
        def partial(n):
            return sum(Q((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(n))
        return partial(14), partial(15)
    a,b = atan(5),atan(239)
    return 16*a[0]-4*b[1],16*a[1]-4*b[0]


pi = pi_interval()
h2, mu2, k2 = win.mass(Q(2))
h4, mu4, _ = win.mass(Q(4))
gamma = log_bounds(4,3)[1]/pi[0]


def frozen():
    # y is squarefree, has valuation 1 at 2, valuation 0 at 3.
    density = quotient((Q(3,2),)*2,product(pi,pi))
    source = quotient(product(log_bounds(3,2), density),win.Z)
    ran = product(source,(Q(2,3),)*2)
    zone = product(source,(Q(5,3),)*2)
    visible = product(zone,(Q(6,25),)*2)
    fraction = quotient(visible,variance(mu2))
    require(fraction[0]>Q(1,8) and visible[0]>Q(".02544"),"inert mass")
    mismatch = product(visible,(2*(1-gamma),)*2)
    require(mismatch[0]>Q(".0462"),"two-width signal")
    source_t = quotient(product(density,(Q(1,6),)*2),win.V)
    require(source_t[0]>Q(".042"),"tracial source")
    rows = []
    for name, interval in [
        ("finite_density",density),("psi_source",source),("psi_range",ran),
        ("psi_both",zone),("tau_source",source_t),("position_variance",variance(mu2)),
        ("directional_variance",visible),("fraction",fraction),
        ("two_width_floor",mismatch)]:
        rows.append([name,fmt(interval[0]),fmt(interval[1]-interval[0])])
    table("frozen","quantity approximate_lower width",rows)
    print("Frozen third-arm block: more than 1/8 of the half-window variance, mismatch above .0462.")


def contrast():
    """Thermal placement for the trace arm. Variance estimate is exact before formatting."""
    rows = []
    for d in (4,8,16,32,64,128,256):
        m = d
        n = int(m*h2[0])
        require(n==int(m*h2[1]),"single cut cell")
        remainder = (m*h2[0]-n,m*h2[1]-n)
        deficit = product(remainder,(1-remainder[1],1-remainder[0]))[1]/m
        after = (1-Q(1,2**d))*(variance(h2)[0]-deficit)
        fraction = after/variance(h2)[1]
        cap = Q(1,2**d)
        if d==64:
            require(fraction>Q(".98") and cap<Q("5.5e-20"),"normalized contrast")
        rows.append([d,m,fmt(after),fmt(fraction),fmt(cap),fmt(4*cap)])
    table("contrast","low_modes position_cells position_floor fraction_floor arrow_share_cap mismatch_cap",rows)
    print("64 low modes: more than 98 percent of the trace bit variance and <5.5e-20 of every off-diagonal norm squared.")


def finite_reflection():
    """Finite placement check. The external sign reversal is a diagnostic, not a null translation."""
    import numpy as np

    rows = []
    for d in (2,4,8):
        m = 4
        n = d*m
        idx = np.arange(n)
        walsh = np.array([[(-1)**((s&t).bit_count()) for t in idx] for s in idx])
        basis = np.array([np.roll(np.diag(w),shift,axis=0).ravel() for shift in range(n)
                          for w in walsh],dtype=float)/np.sqrt(n)
        require(np.max(abs(walsh@walsh.T-n*np.eye(n)))==0, "Walsh transform")
        weights = 2.**(-np.arange(1,n*n+1,dtype=float))
        weights /= weights.sum()
        sign = np.ones(n*n)
        sign[d:n] = -1

        def rep(x):
            return (basis@np.kron(x,np.eye(n)))@basis.T

        def tag(x):
            return sign[:,None]*x*sign[None,:]

        def sq(x):
            return weights@(abs(x)**2).sum(axis=0)

        a = np.eye(n,k=-n//2)
        A = rep(a)
        P = rep(a.T@a)
        B = tag(A)
        require(np.max(abs(B.T@B-tag(P)))<1e-12,"conjugation")
        require(abs(weights@np.diag(P)-.5)<1e-12,"restricted law")
        pos = sq(P-tag(P))
        direct = sq(A-B)
        reverse = sq((A.T-B.T)@A)+sq((A.T-B.T)@B)
        require(pos>=1-2.**(-d)-1e-12 and direct<=2*2.**(-d)+1e-12,
                "placement")
        require(reverse>=pos-1.e-12,"return estimate")
        rows.append([d,fmt(pos),fmt(direct),fmt(reverse/8),fmt(pos/8)])
    table("reflection","low_modes source_mismatch direct_arrow return_success minimum",rows)
    print("Matrix placements preserve the tracial law. The two reverse tests retain the source change.")


def hidden_sign():
    """Check the two multiplicative characters, including inverse arrows and role order."""
    def unit(x,p):
        t=x
        v=0
        while t%p==0:
            v+=1
            t//=p
        return v,t
    def char(x):
        n,d=x.numerator,x.denominator
        H = (-1)**sum(unit(z,p)[0] for z in (n,d) for p in (2,3))
        u=unit(n,23)[1]*pow(unit(d,23)[1],-1,23)%23
        return H,1 if pow(u,11,23)==1 else -1
    def tag(h,s):
        return 1 if s==1 else h
    for q,expected in [(Q(2),(-1,1)),(Q(3,2),(1,1)),(Q(9,4),(1,1))]:
        require(char(q)==expected,"single marks")
    for n in range(1,101):
        for d in range(1,n+1):
            q=Q(n,d)
            h,s=char(q)
            h2,s2=char(1/q**2)
            require(h*h*h2==s*s*s2==1, "joint character")
    for h in (1,-1):
        for s in (1,-1):
            require(tag(h,s)*tag(-h,s)==s,"doubling sign")
    print("The joint sign also preserves every internal role permutation and the old 3/2 preparations.")


def partner_rates():
    """First and third go to role 1. Second goes to role 2. Filter the other linear role."""
    # Exact height-independent bounds use arithmetic integrals and the near-label strip.
    V = win.V[0]
    lam = h2[0]**2*h4[0]
    require(lam>Q(".000248"),"doubling weight")
    rows=[]
    for i in (1,2,3):
        source = h2[0] if i==2 else mu2[0]
        match = (k2[0] if i==2 else h2[0]-h4[1])
        mplus = match*mu4[0]/4
        mminus = match*mu4[0]/(2 if i==2 else 1)
        full = (mu2[0] if i==2 else h2[0])*mu4[0]/4
        for m in (1,4,8,16,32,64,128,256,512,1024):
            tail = 5/(6*V**3*m**3)
            scale = lam/(lam+tail)
            # ratio using lower lambda is conservative, not a normalization prescription
            direct = scale**4*mplus*mminus/8
            average = direct/16
            if m==64:
                require(average>Q("2.5e-8") and scale**4/128>Q(".0062"),"finite-bin retention")
                require(1/mplus+1/mminus<1214, "expected preparation budget")
            if m==128:
                require(average>Q("3.1e-8"),"higher resolution retention")
            rows.append([i,m,*(fmt(x) for x in (source,full,mplus,mminus,tail,scale,direct,average,scale**4/128,1/mplus+1/mminus))])
    table("retention","arm cells source full_partner plus minus tail_cap scale_floor crossed averaged ready_averaged expected_inputs_cap",rows)
    print("At 64 cells every averaged success bound exceeds 2.5e-8 times the directional mismatch.")


if __name__ == "__main__":
    frozen()
    contrast()
    finite_reflection()
    hidden_sign()
    partner_rates()
