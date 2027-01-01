"""Coherent transitions at two modular cuts. Run with python3 -B checks.py.

Arithmetic bounds use rational enclosures. Finite matrices and sampling scales
are diagnostics. Run with the adjacent fronts directory, NumPy and SciPy available.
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
    # Blind to all powers of 3/2 and all rational squares simultaneously.
    # E: x in (1/4,1/3], v_2=v_3=1, v_13=0, squarefree everywhere.
    # 13/6 sends E to a squarefree part of x>1/2 with v_2=v_3=0.
    c=quotient((Q(13,28),)*2,product(pi,pi))
    e=quotient(product(log_bounds(4,3),c),win.Z)
    f=product(e,(Q(6,13),)*2)
    visible=product(e,(Q(6,19),)*2)
    fraction=quotient(visible,variance(mu2))
    require(fraction[0]>Q(".02168") and visible[0]>Q(".004412"),"all old powers")
    for name,interval in (("powers_density",c),("powers_source",e),("powers_range",f),
                          ("powers_visible",visible),("powers_fraction",fraction)):
        rows.append([name,fmt(interval[0]),fmt(interval[1]-interval[0])])
    table("frozen","quantity approximate_lower width",rows)
    print("All 3/2 powers and all square steps can miss more than 2.168 percent of the bit variance.")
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
        reverse = sq((A.T-B.T)@A)
        require(pos>=1-2.**(-d)-1e-12 and direct<=2*2.**(-d)+1e-12,
                "placement")
        require(direct+reverse>=pos/2-1.e-12,"combined estimate")
        rows.append([d,fmt(pos),fmt(direct),fmt((direct+reverse)/8),fmt(pos/16)])
    table("reflection","low_modes source_mismatch direct_arrow combined_success minimum",rows)
    print("Matrix placements preserve the tracial law. The forward and return tests retain the source change.")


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
    # For an arbitrary prescribed label outside the old powers, choose a product
    # of three independent quadratic characters killing that label and 3/2.
    def unit_sign(x,p):
        a=unit(x.numerator,p)[1]*pow(unit(x.denominator,p)[1],-1,p)%p
        return 1 if pow(a,(p-1)//2,p)==1 else -1
    def signs(x):
        return tuple(unit_sign(x,p) for p in (5,7,11))
    def killed(vec,bits):
        return sum(bit for i,bit in enumerate((b<0 for b in vec)) if bits>>i&1)%2==0
    def valuation(x,p):
        return unit(x.numerator,p)[0]-unit(x.denominator,p)[0]
    b=Q(3,2)
    from math import isqrt
    primes=[p for p in range(5,101) if all(p%d for d in range(2,isqrt(p)+1))]
    for a in range(2,101):
        for d in range(1,a):
            q=Q(a,d)
            require(any(killed(signs(q),k) and killed(signs(b),k) for k in range(1,8)),
                    "common character")
            vals=[valuation(q,2)+valuation(q,3)]+[valuation(q,p) for p in primes]
            require(any(vals)==(q!=b**valuation(q,3)), "separating valuation")
    print("Common unit signs and separating valuations checked through numerator 100.")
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
            def floor(r,a,b):
                f = r*r*a
                g = f*r*r*b
                return f*g/(8*(f+g))
            direct = floor(scale,mplus,mminus)
            average = floor(scale/2,mplus,mminus)
            ready = floor(scale/2,1,1)
            # The full pulse has norm below 0.027, also after a single compression.
            # These two choices avoid using the narrower m-dependent cap as the scale.
            raw = floor(lam/2,mplus,mminus)
            full_norm = floor(lam/Q(".054"),mplus,mminus)
            require(raw>Q("1.27e-22") and full_norm>Q("2.39e-16"), "unscaled and full-norm bounds")
            if m==64:
                require(direct>Q("4.2e-7") and scale>Q(".94478"), "crossed at 64 cells")
                require(average>Q("2.5e-8") and ready>Q(".005"),"finite-bin retention")
                require(1/mplus+1/mminus<1214, "expected preparation budget")
            if m==128:
                require(average>Q("3.1e-8"),"higher resolution retention")
            rows.append([i,m,*(fmt(x) for x in (source,full,mplus,mminus,tail,scale,direct,average,ready,1/mplus+1/mminus,raw,full_norm))])
    table("retention","arm cells source full_partner plus minus tail_cap scale_floor crossed averaged ready_averaged expected_inputs_cap raw_averaged full_norm_averaged",rows)
    print("With one pair of bins even the unscaled averaged operator gives a factor above 1.27e-22.")
    print("At 64 cells every averaged success bound exceeds 2.5e-8 times the directional mismatch.")


def finite_crossed_experiment():
    """Two fresh partners for the two coherent tests. Contract C before forming the product with B."""
    import numpy as np
    from scipy.linalg import expm

    rng = np.random.default_rng(3719)
    labels = tuple(map(Q,("1/4","1/2","3/4","1")))
    n = len(labels)
    x = np.array([float(y) for y in labels])
    I = np.eye(n)

    def dist(k):
        a = x**(-k)
        return a/a.sum()

    def shift(q):
        return np.array([[float(z==q*y) for y in labels] for z in labels])

    def block(a,k,f,r):
        return np.kron(np.kron(a,k),np.kron(f,r))

    def weighted(M,rho):
        return (abs(M)**2).sum(axis=0)@rho

    def value(A,Ar,rho):
        return (weighted(A-Ar,rho),weighted((A-Ar).T.conj()@A,rho))

    def partial(A,rho):
        t=A.reshape(n,n**3,n,n**3)
        return np.einsum("brcr,r->bc",t,rho)

    ratios = sorted({z/y for z in labels for y in labels if z>y})
    rows=[]
    for cells in [1,2]:
        def bin_id(x):
            return int(np.ceil(2*cells*(x-Q(1,2))))
        def mask(q):
            return np.array([[float(z==q*y and Q(1,4)<y<=Q(1,2) and z>Q(1,2)
                                    and bin_id(z)==bin_id(2*y)) for y in labels] for z in labels])

        terms=[(q,shift(q),mask(q)) for q in ratios if mask(q).any()]
        require((len(terms)==2 if cells==1 else len(terms)==1),"alias count")
        rate={q:(s.sum()/n)**3 for q,s,f in terms}
        denom=sum(rate.values())
        crossed=sum(rate[q]/denom*block(s,I,f,s.T) for q,s,f in terms)
        ordinary=sum(rate[q]/denom*block(I,s,f,s.T) for q,s,f in terms)
        for kind,weight in (("crossed",1.),("averaged",.5)):
            L = weight*crossed+(1-weight)*ordinary
            require(np.linalg.norm(L,2)<=1+1e-12,"valid contraction")
            for mode in [0,1]:
                # Target t and matching copy k have identical law, f is the other ordinary record.
                t,k,f0,r0 = dist(mode),dist(mode),dist(1-mode),dist(2)
                for ready in (0,1):
                    f1,f2 = f0.copy(),f0.copy()
                    r1,r2 = r0.copy(),r0.copy()
                    if ready:
                        s = shift(2)
                        for h,mx in [(f1,mask(2)),(f2,mask(2).T),(r1,s.T),(r2,s)]:
                            h *= mx.sum(axis=0)
                            h /= h.sum()
                    B = np.kron(k,np.kron(f1,r1))
                    C = np.kron(k,np.kron(f2,r2))
                    h = rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
                    u = expm(.7j*(h+h.T.conj()))
                    Ua = block(u,I,I,I)
                    moved = Ua@L@Ua.conj().T
                    diff = L-moved
                    # Trace out C in (L-L') (L-L')*, using the untouched partners.
                    H = partial(diff@diff.T.conj(),C)
                    rho = np.kron(t,B)
                    signal = (weighted(diff,rho)+(np.diag(L.T.conj()@np.kron(H,np.eye(n**3))@L)@rho).real)/8
                    def mass(X,f,r,inverse):
                        if inverse:
                            f,r=f.T,r.T
                        return (np.kron(f,r).sum(axis=0)@X.reshape(n,n*n).sum(axis=0))
                    lower = 0
                    for q,s,f in terms:
                        mplus = mass(B,f,s.T,False)
                        mminus = mass(C,f,s.T,True)
                        z = u@s@u.conj().T
                        proj=s.T@s
                        mismatch=weighted(proj-u@proj@u.conj().T,t)
                        forward,reverse=value(s,z,t)
                        require(forward+reverse>=mismatch/2-1e-12,"projector estimate")
                        fcoef=(weight*rate[q]/denom)**2*mplus
                        rcoef=fcoef*(weight*rate[q]/denom)**2*mminus
                        lower+=(fcoef*forward+rcoef*reverse)/8
                        if q==2:
                            bound=fcoef*rcoef*mismatch/(8*(fcoef+rcoef))
                    require(signal>=lower-1e-12 and lower>=bound-1e-12 and bound>0,"two fresh partners")
                    if cells==2 and weight==1:
                        require(abs(signal-lower)<1e-12,"isolated term")
                    rows.append([cells,kind,mode,ready,fmt(signal),fmt(lower),fmt(bound)])
    table("experiment","bins operation arithmetic_target ready full paired_terms doubling_floor",rows)
    print("All 16 finite tests retain the doubling term, with or without overlapping labels.")


def return_only():
    """A diagnostic for noncommuting source projections, without assuming a local net."""
    import numpy as np
    e,g,z=np.eye(3)
    A=np.outer(z,e)
    rows=[]
    for c in (.1,.5,.9,.99,.999,.9999):
        s=np.sqrt(1-c*c)
        f=c*e+s*g
        psi=(e-f)/np.sqrt(2-2*c)
        u=np.array([[-c,-s,0],[-s,c,0],[0,0,-1.]])
        B=u@A@u.T
        require(np.linalg.norm(B-np.outer(z,f))<1.e-14 and
                np.linalg.norm(u@psi-psi)<1.e-12,"invariant state")
        D=np.linalg.norm((A.T@A-B.T@B)@psi)**2
        r=sum(np.linalg.norm((A-B).T@Y@psi)**2 for Y in (A,B))
        forward=np.linalg.norm((A-B)@psi)**2
        single=np.linalg.norm((A-B).T@A@psi)**2
        require(abs(r/D-2*(1-c)/(1+c))<1.e-11 and forward+single>=D/2,
                "return alone can miss a change")
        rows.append([fmt(c),fmt(D),fmt(r/D),fmt((forward+single)/(8*D))])
    table("return_only","overlap source_mismatch reverse_sum_ratio combined_ratio",rows)
    print("Noncommuting source example rejects a uniform reverse-only argument.")


def bins():
    """Check the finite bin rule on a rational grid. The tail proof covers every label."""
    from math import gcd
    rows=[]
    for m in (1,4,16,64,128):
        counts=0
        for a in range(2,160):
            for d in range(1,a):
                if gcd(a,d)!=1:
                    continue
                # Preimage of an output cell and its halved input overlap in positive length.
                matched=any(a*j<2*d*(j+1) and 2*d*j<a*(j+1) for j in range(m,2*m))
                if a==2*d:
                    require(matched,"doubling selected")
                elif matched:
                    counts+=1
                    require(a>m and abs(a-2*d)*m<a,"near-label strip")
        rows.append([m,counts,fmt(5/(6*win.V[0]**3*m**3))])
    table("bins","cells competing_labels_below_160 tail_cap",rows)
    print("All binned labels through numerator 159 obey the strip and the doubling arm remains.")


def high_shell():
    """All ordinary shifts of bounded height are silent on part of the top real shell."""
    from math import isqrt
    rows=[]
    for h in (4,8,16,32,64,128,256,512,1024,2048):
        a = Q(1)
        for p in range(2,h+1):
            if all(p%d for d in range(2,isqrt(p)+1)):
                a *= Q(p-1,p)
        require(a>=Q(1,h),"top shell")
        mass = a/(2*win.V[1])
        direction = mass/4
        tail = 1/(win.V[0]**3*h**2)
        ratio = 4*tail**2/direction
        require(ratio<=32*win.V[1]/(win.V[0]**6*h**3),"tail ratio")
        rows.append([h,fmt(mass),fmt(direction),fmt(tail),fmt(ratio)])
    table("ceiling","height cell_mass_floor position_floor tail_cap ratio_cap",rows)
    print("The unscaled full pulse need not control the directional variance of the 3/4 event.")


if __name__ == "__main__":
    frozen()
    contrast()
    finite_reflection()
    hidden_sign()
    partner_rates()
    finite_crossed_experiment()
    return_only()
    bins()
    high_shell()
