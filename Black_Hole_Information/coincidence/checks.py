"""Numerical checks for the coincidence study. Run from this directory."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
import math
from pathlib import Path
import sys
import numpy as np
from scipy.special import sici
from scipy.linalg import expm
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'fronts'))
import check_fronts as win


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def near(x, y, eps=1.e-10):
    require(abs(x-y) < eps*max(1.e-20, abs(x), abs(y)), (x, y))


def save(stem, header, rows):
    with open(stem+'.csv', 'w', newline='', encoding='utf8') as f:
        w=csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def gamma(r):
    require(1 < r < 5, 'illustrated ratios')
    h=win.mass(r)[0]
    g,m=win.mass(r*r)[:2]
    # gamma^2 = h^5 g^2 m / r^2
    p=[a**5*b**2*c/r**2 for a,b,c in zip(h,g,m)]
    require(0 < p[0] <= p[1] < p[0]*(1+Q(1,10**11)),'rate enclosure')
    return math.sqrt(float(sum(p)/2))


def rates():
    rows=[]
    for r in [Q(3,2),Q(4,3),Q(2),Q(3),Q(5,4),Q(9,8),Q(17,16),Q(65,64),
              Q(257,256),Q(1025,1024)]:
        c=gamma(r)
        H=r.numerator
        rows.append((str(r),H,f'{c:.12g}',f'{1/c:.12g}',f'{H**5.5*c:.9g}'))
    save('rates','label height rate reciprocal scaled',rows)
    print('Ten rates from the previous fixed-point shell enclosures.')
    print('Rates at 3/2, 4/3 and 257/256:',*(rows[j][2] for j in [0,1,8]))


def one_tag():
    # Independent finite matrix analogue. Only the selected tag contributes.
    # The finite graph is used for the selection and normalization identities.
    labs=[1,2,3,4,6,8,9,12]
    n=len(labs)
    tau=np.ones(n)/n
    psi=1/np.asarray(labs,dtype=float)
    psi/=psi.sum()
    @lru_cache(None)
    def W(r):
        return np.array([[int(i==r*j) for j in labs] for i in labs],dtype=float)
    def inner(y,x,law):
        return np.sum(law*np.diag(y.T@x))
    def normalize(X,law):
        return X/math.sqrt(inner(X,X,law))
    t=Q(3,2)
    marks=sorted({Q(i,j) for i in labs for j in labs})
    tags=[]
    for r in marks:
        if r!=1 and r*r in marks:
            h=inner(W(r),W(r),tau)
            h2=inner(W(r*r),W(r*r),tau)
            tags.append((r,h*h*h2))
    c=next(w for r,w in tags if r==t)
    H=inner(W(t),W(t),tau)
    M=inner(W(1/t**2),W(1/t**2),psi)
    count=0
    for q in marks:
        for r in marks:
            left=normalize(W(r),psi)
            right=normalize(W(q),psi)
            raw=sum(w*inner(left,W(a)@right,psi)*
                    inner(normalize(W(t),tau),W(a),tau)*
                    inner(normalize(W(1/t**2),psi),W(1/a**2),psi) for a,w in tags)
            pred=c*math.sqrt(H*M)*inner(left,W(t)@right,psi)
            near(raw,pred)
            if raw!=0:
                require(r==q*t,'degree')
                count+=1
    require(count>=3,'nonzero transitions')
    print(f'Finite independent tag check: {len(marks)**2} entries, {count} nonzero.')


def words():
    # Any shift in the illustrated finite band can be approximated using two marks.
    a,b=math.log(1.5),math.log(4/3)
    target=math.log(257/256)
    rows=[]
    for budget in [4,12,32,64,128,256,512,1024,2048,4096,8192,16384,32768]:
        # m up-steps times a and n down-steps times b. Include the identity word.
        err,m,n=min((abs(i*a-j*b-target), i, j) for i in range(budget+1)
                    for j in [min(budget-i, max(0, round((i*a-target)/b)))])
        i,j=m,n
        here=peak=0.
        while i or j:
            if (here<=0 and i) or not j:
                here+=a
                i-=1
            else:
                here-=b
                j-=1
            peak=max(peak,abs(here))
        require(peak<=max(a,b)+1.e-11,'balanced order')
        near(abs(here-target),err,2.e-8)
        rows.append((budget,m,n,m+n,f'{err/(2*math.pi):.11g}',f'{peak/(2*math.pi):.9f}'))
    save('words','budget up down length frequency_error max_prefix',rows)
    print('Approximation of 257/256 within 32768 steps:', rows[-1][4], 'in frequency.')



# Common-source integrals in u=1/x. All shell boundaries and divisors are integers
# in units of 1/lcm(denominators). The normalization Z cancels from b.
cut=64
levels=[1]
for j in range(1, max(800,8*cut)+2):
    levels.append(math.lcm(j,levels[-1]))


@lru_cache(None)
def raw(*qs):
    scale=math.lcm(*(q.denominator for q in qs))
    require(min(qs)>=Q(1,8) and max(qs)<=8,'table limits')
    ratios=[(q.numerator,q.denominator,q.numerator*(scale//q.denominator))
            for q in sorted(set(qs+(Q(1),)))]
    lo=max(t for a,b,t in ratios)
    cap=cut*scale
    points={cap}
    for a,b,step in ratios:
        points.update(range((-(-lo//step))*step,cap,step))
    points=sorted(points)
    vals=[]
    for u,v in zip(points,points[1:]):
        div=1
        for a,b,step in ratios:
            ell=levels[u//step]
            div=math.lcm(div,b*(ell//math.gcd(a,ell)))
        vals.append(math.log1p((v-u)/u)/div)
    return math.fsum(vals)


def weight(q,r):
    x,y=q,r*q
    w=raw(x,y)/math.sqrt(raw(x)*raw(y))
    require(0<w<=1+1.e-13,'weighted contraction')
    return w


def cells_test():
    for q,r in [(Q(1),Q(2)),(Q(3,2),Q(4,3)),(Q(6,5),Q(3,2)),
                (Q(8,7),Q(2)),(Q(4,5),Q(2)),(Q(3),Q(2))]:
        v=win.midpoint(win.raw(q,r*q)[1])
        near(raw(q,q*r),v,2.e-10)
    print('Six source integrals compared against the earlier independent fixed-point sum.')


def index2(q):
    # Exact floor of log_2(q).
    n=q.numerator.bit_length()-q.denominator.bit_length()
    return n-int(q<Q(2)**n)


def block(L, r=Q(2)):
    # Input bins [2^j,2^(j+1)), output translated by one bin.
    labels={Q(a,b):max(a,b)/min(a,b) for a in range(1,L+1)
            for b in range(1,L+1) if a!=b and math.gcd(a,b)==1}
    masses={j:0. for j in range(-3,3)}
    coeff={j:0. for j in range(-3,2)}
    for q,v in labels.items():
        j=index2(q)
        if j in masses:
            masses[j]+=v
        if j in coeff and r*q in labels:
            coeff[j]+=math.sqrt(v*labels[r*q])*weight(q,r)
    data=np.array([coeff[j]/math.sqrt(masses[j]*masses[j+1]) for j in coeff])
    require(min(data)>0 and max(data)<=1.,'binned rates')
    return data


def binned_test():
    rows=[]
    for L in [12,24,48,96]:
        data=block(L)
        rows.append([L]+[f'{v:.11f}' for v in data])
    save('bands','height octave_m3 octave_m2 octave_m1 octave_0 octave_1',rows)
    print('Five positive compressed transitions at height 96:',*rows[-1][1:])
    # Compare the fastest and slowest normalized bin. The tag rate is factored out.
    i=np.argmax(data)
    j=np.argmin(data)
    beta=data[[i,j]]
    g=np.array([1.,1.])/math.sqrt(2)
    h=np.array([1.,-1.])/math.sqrt(2)
    H=np.block([[np.zeros((2,2)),np.diag(beta)],[np.diag(beta),np.zeros((2,2))]])
    vals,vec=np.linalg.eigh(H)
    sign=(vec*np.sign(vals))@vec.T
    require(np.linalg.norm(sign[2:,:2]-np.eye(2))<1.e-14,'spectral sign')
    require(abs(h@sign[2:,:2]@g)<1.e-13,'polar cancellation')
    rows=[]
    for t in [1.,4.,16.,64.,256.,1024.,4096.]:
        exact=np.sin(t*beta)
        W=expm(-1j*t*H)
        require(np.linalg.norm(1j*W[2:,:2]-np.diag(exact))<1.e-11,'Rabi')
        transfer=h@(exact*g)
        filtered=(2/math.pi)*sici(t*beta)[0]
        measured=h@(filtered*g)
        bound=4/(math.pi*t*min(beta))
        require(max(abs(filtered-1.))<=bound,'sine integral tail')
        if t<=64.:
            brute=quad(lambda u: (math.sin(u*beta[0])-math.sin(u*beta[1]))/(math.pi*u),
                       0,t,epsabs=1.e-13)[0]
            near(measured,brute,1.e-10)
        rows.append([int(t),f'{transfer:.10f}',f'{measured:.10f}',f'{bound:.10g}'])
    save('response','scaled_time raw sign_approx bound',rows)
    print(f'Extreme input bins {i-3} and {j-3}. Raw slope {h@(beta*g):.9f}, sign matrix element zero.')


def dyadic_barrier():
    # Verify the pointwise prime factor in the ratio bound with rho=3/4 and r=2.
    rows=[]
    for m in range(16,801):
        p=[j for j in range(3*m//4+1,m+1) if j>=2 and
           all(j%i for i in range(2,math.isqrt(j)+1))]
        for b in [1,2,3,30,210,math.prod(p),levels[m]]:
            L=levels[m]//math.gcd(b,levels[m])
            n=3*m//4
            D=levels[n]//math.gcd(b,levels[n])
            require(L%(D*math.prod(j for j in p if b%j))==0,'shell divisibility')
        if m in (32,64,128,256,512,800):
            rows.append([m,len(p),f'{math.prod(2/j for j in p):.6g}',
                         f'{(2/3)**len(p):.6g}'])
    save('primes','shell primes height_factor heat_factor',rows)
    print('5495 divisibility checks for the high-frequency tail estimate.')



def chart_test():
    # g(z)=sin^2(pi z) on [0,1], h(z)=g(z-2).
    # The past dilation filter in log position preserves the upper endpoint.
    def area(z):
        return 2*math.pi**2*(np.exp(z)-1)/(z*(z*z+4*math.pi**2))
    def integ(fn,a,b):
        return sum(c*quad(lambda x: part(fn(x)),a,b,epsabs=1.e-14)[0]
                   for part,c in [(np.real,1.),(np.imag,1j)])
    def f(z):
        return math.sin(math.pi*z)**2
    rows=[]
    for l in [.6,1.,2.]:
        A=2*l*area(-l)
        B=A*math.exp(-2*l)
        def ug(z):
            return -f(z)+2*l*integ(lambda v:math.exp(-l*(v-z))*f(v),z,1)
        for r in [Q(1),Q(3,2),Q(4,3),Q(2),Q(257,256)]:
            k=math.log(float(r))/(2*math.pi)
            val=B*1j*k/(2*l-1j*k)*area(l-1j*k)
            direct=A*B/(2*l-1j*k)+B*integ(lambda z:np.exp((l-1j*k)*z)*ug(z),0,1)
            require(abs(val-direct)<1.e-13,'chart integral')
            require((abs(val)==0)==(r==1),'no further zeros')
            rows.append([l,str(r),f'{abs(val):.12g}',f'{abs(direct-val):.6g}'])
    save('chart','lambda ratio absolute_overlap integral_error',rows)
    print('Disjoint physical smears, filtered marked overlap at lambda=1 and r=3/2:',rows[6][2])


def cyclic_test():
    # A finite spectral illustration. It makes no continuum approximation.
    n=17
    S=np.roll(np.eye(n),1,axis=0)
    g=np.ones(n)/math.sqrt(n)
    h=np.exp(2j*math.pi*np.arange(n)/n)/math.sqrt(n)
    rows=[]
    for d in [0.,.1,1.e-3,1.e-6,1.e-9]:
        gain=1-d*(2-np.cos(2*math.pi*np.arange(n)/n))/3
        C=S@np.diag(gain)
        diff=np.linalg.norm(S-C,2)
        require(diff<=d+1.e-15 and min(gain)>0,'positive contraction')
        jump=abs(h.conj()@C@g)
        require(abs(jump-d/6)<1.e-15,'cyclic amplitude')
        stabilizer=sum(np.array_equal(np.roll(gain,j),gain) for j in range(n))
        require(stabilizer==(n if d==0 else 1),'finite period test')
        rows.append([d,stabilizer,n*n//stabilizer,f'{diff:.10g}',f'{jump:.10g}'])
    save('stability','delta commutant_dim algebra_dim operator_error amplitude',rows)
    print('Cyclic control. Algebra dimensions at and off the sign limit:',rows[0][2],rows[1][2])

def balance_and_contact():
    # Start from the identity arrow in either port. Integrate the two
    # source sets separately before comparing the squared transfers.
    for r in (Q(3,2),Q(4,3),Q(2)):
        fwd=weight(Q(1),r)**2
        rev=weight(Q(1),1/r)**2
        near(fwd/rev,float(r))
        near(fwd,win.midpoint(win.mass(r)[1]))
        near(rev,win.midpoint(win.mass(1/r)[1]))
    print('Forward/reverse transfer ratio on the same identity arrow: r at 3/2, 4/3 and 2.')

    # Two common log translations resolve the two complex matrix elements.
    a,b=[math.log(x)/(2*math.pi) for x in (3/2,4/3)]
    t=2*math.pi**2/math.log(9/8)
    phases=np.exp(-1j*np.outer([0.,t],[a,b]))
    require(np.linalg.norm(phases.conj().T@phases-2*np.eye(2))<1.e-13,'phase isolation')
    terms=np.array([0.31+0.27j,-0.32-0.26j])
    shots=phases@terms
    require(np.linalg.norm(phases.conj().T@shots/2-terms)<1.e-13,'two-term recovery')
    print(f'Two common shifts resolve the two labels at log shifts 0 and {t:.12g}.')


if __name__=='__main__':
    rates()
    one_tag()
    words()
    cells_test()
    binned_test()
    dyadic_barrier()
    chart_test()
    cyclic_test()
    balance_and_contact()
