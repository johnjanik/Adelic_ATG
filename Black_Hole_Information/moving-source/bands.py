"""Large prime pairs as address labels. Small-band bounds use exact fractions."""
from math import log, pi, sin, isqrt
from rates import F, V, Z, q, PI, write, show, ln, coupling
from arithmetic import integral


def f(x,i):
    return 1-(1-1/x)/V[i]


def g(r,i):
    return f(r,i)**2*f(r*r,i)


def transfer():
    # For a,b primes >= 256 any exceptional shell has index >= b.
    # b^j tau(P_{r^j}) differs from f(r^j) by at most b^2 times
    # the normalized trace tail, j=1,2.
    eps=F(1,10**55)
    assert (256**2)*F(4,256*2**256)/V[0] < eps
    low,hi=q/F('1.005'),F('1.055')
    assert low*F('.75')>F('.76') and F('.75')/hi**2>F('.5')
    assert (hi*F('.76'))<1
    # Bound H^4 lambda / g(q) and log(r) / log(q) independently.
    r1=(g(hi,0)-4*eps)/(F('1.005')**4*g(q,1))
    r2=(g(low,1)+4*eps)/g(q,0)
    w1=ln(low,0)/ln(q,1)
    w2=ln(hi,1)/ln(q,0)
    print('Scaled coupling ratio',*show((r1,r2),10))
    print('Modular frequency ratio',*show((w1,w2),10))
    print('Pulse strength divided by H^4',*show((PI[0]/(4*g(q,1)),PI[1]/(4*g(q,0))),10))
    guaranteed=(1-(PI[1]/2*max(1-r1,r2-1))**2)*(1-(PI[1]/2*max(1-w1,w2-1))**2)
    print('Uniform conditional arrival lower',show((guaranteed,F(1)),10)[0])
    assert guaranteed>F('.96')
    for a,b in [(1061,1009),(1051,1009),(4211,4001)]:
        r=F(a,b)
        assert r.numerator==a
        h=coupling(r)
        # The independent depth-56 enclosure is wider than the prime-tail estimate.
        lo,hi=(g(r,0)-4*eps)/b**4,(g(r,1)+4*eps)/b**4
        assert max(h[0],lo)<=min(h[1],hi) and h[1]/h[0]<1+F(1,10**7)
        integral.cache_clear()


def primes(n):
    mask=bytearray([1])*(n+1)
    mask[:2]=bytes(2)
    for i in range(2,isqrt(n)+1):
        if mask[i]:
            mask[i*i:n+1:i]=bytes((n-i*i)//i+1)
    return mask


def sample():
    # Approximate masses only for the display table.
    Hs=[1000,2000,5000,10000,20000,50000,100000,200000,500000,1000000]
    prime=primes(211*Hs[-1]//200)
    rows=[]
    norm=log(76/75)**2*.01/(float(V[0]*Z[0]**2)*(pi**2/6)**2)
    for h in Hs:
        numerators=[j for j in range(210*h//200,211*h//200+1) if prime[j]]
        denominators=[j for j in range(h,201*h//200+1) if prime[j]]
        if not numerators or not denominators:
            continue
        mass=norm*sum(1/a**2 for a in numerators)*sum(1/b**2 for b in denominators)
        strength=pi*h**4/(4*float(g(q,0)))
        def load(a,b):
            r=a/b
            val=1-(1-1/r)/float(V[0])
            amp=val**2*(1-(1-1/r**2)/float(V[0]))/b**4
            return sin(2*strength*amp)**2*sin(pi*log(r)/(2*log(1.05)))**2
        minimum=min(load(a,b) for a in numerators for b in denominators)
        assert minimum>.96
        rows.append([h,len(numerators),len(denominators),f'{mass:.11g}',
                     f'{-log(mass):.9f}',f'{strength:.11g}',f'{minimum:.9f}'])
        print('Prime band',h,'pairs',len(numerators)*len(denominators),'mass',f'{mass:.7g}')
    write('bands','height numerators denominators mass entropy_nats strength min_arrival',rows)


if __name__=='__main__':
    transfer()
    sample()
