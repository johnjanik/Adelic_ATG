"""Read out the free-invariant coherence using the original local pulses."""
from fractions import Fraction as F
from math import sin, cos, pi, log, factorial, prod
from itertools import product
import numpy as np
from scipy.linalg import norm, expm
from separate import X, marks, words, weights, seed, triple
from circulation import coupling, PI, lower, upper, write, ln
from energy import mass


freq = [tuple(2*x for x in coupling(z)) for z in marks]
base = [prod(mass(z)[i]*(z-1)/2 for z in marks) for i in range(2)]
parity = np.array([(-1)**sum(w) for w in words])


def trig(j, u, start):
    # Evaluate at the lower endpoint with a degree-40 Taylor polynomial.
    # Clear rational denominators using a fixed precision argument.
    f, g = freq[j]
    scale = 10**24
    x = F(int(f*u*scale), scale)
    err = (g*u-x) + x**41/factorial(41)
    y = sum((-1)**k * x**n/factorial(n)
            for k, n in enumerate(range(start, 41, 2)))
    return y-err, y+err


def visibility(u):
    s = [trig(j,u,1) for j in range(3)]
    assert min(x for x,y in s)>0
    return tuple(prod(t[i] for t in s) for i in range(2))


def slope(u):
    l, h = 0, 0
    for j in range(3):
        sn = trig(j,u,1)
        assert sn[0]>0
        co = trig(j,u,0)
        row = [x*y/z for x,y,z in product(freq[j],co,sn)]
        l += min(row)
        h += max(row)
    return l,h


def certificate():
    assert all(2960*b<PI[0] for a,b in freq)
    left,right=F('2197.7391'),F('2197.7393')
    sl=slope(left)
    assert sl[0]>0 and slope(right)[1]<0
    v=visibility(left)
    gap=(right-left)*sl[1]
    assert 0<gap<F(1,2)
    # Log concavity and exp(x) <= 1/(1-x) for 0 <= x < 1.
    peak=(v[0],v[1]/(1-gap))
    print('Unique first-lobe optimum between 2197.7391 and 2197.7393')
    print('Peak contrast fraction between',lower(peak[0],11),upper(peak[1],11))
    rows=[]
    for s in [6,140,500,1000,1500,2000,2500,2960]:
        t=visibility(s)
        a=[2*base[i]*t[i] for i in range(2)]
        assert t[0]>F('0.00000002611')
        rows.append([s, lower(t[0],13), upper(t[1],13), lower(a[0]*t[0],37),
                     upper(a[1]*t[1],37),lower(a[0]*peak[0],37),upper(a[1]*peak[1],37),
                     lower(a[0],37),upper(a[1],37)])
        if s==140:
            print('At s=140, equal pulses, common optimum and separate optimum')
            print(*rows[-1][3::2])
    write('parity','s fraction_lo fraction_hi equal_lo equal_hi common_lo common_hi local_lo local_hi',rows)


def average():
    ratios=sorted({a/b for a,b in product(weights,repeat=2) if a>b})
    assert len(ratios)==9
    assert sum(PI[1]/ln(r,0) for r in ratios)<F('194.41')
    delays=[pi/log(r) for r in ratios]
    t=np.array([sum(d*i for i,d in zip(u,delays)) for u in product([0,1],repeat=len(delays))])
    W=np.exp(1j*np.outer(t,np.log(list(map(float,weights)))))
    mask=np.equal.outer(weights,weights)
    assert norm(W.T@W.conj()/len(t)-mask)<2e-14
    print('Free average checked on',len(t),'waits. Largest delay',f'{t.max():.8f}')
    return mask


def check():
    mask=average()
    f=[float(sum(g)/2) for g in freq]
    H=sum(.5*f[j]*triple([X if k==j else np.eye(2) for k in range(3)]) for j in range(3))
    count=0
    for s in [6,140,1000,2197.7392,2960]:
        rho=triple([seed(z,s) for z in marks])
        A=rho[4,3].imag
        assert A>0
        diff=(rho-rho.conj())*mask
        assert abs(norm(diff,ord='nuc')/2-2*A)<1e-14*A
        # Direct derivatives of the even probability under the sum generator.
        d=diff
        target=2*A*prod(x/2 for x in f)
        for n in range(1,4):
            d=1j*(H@d-d@H)
            p=sum(np.diag(d)[parity==1])
            assert abs(p-(48*target if n==3 else 0))<1e-12*target
        for times in [[u]*3 for u in [0,6,-140,s,2197.7392,2960]]+[[pi/(2*x) for x in f]]:
            U=triple([expm(.5j*x*t*X) for x,t in zip(f,times)])
            diag=np.diag(U@diff@U.conj().T).real
            v=prod(sin(x*t) for x,t in zip(f,times))
            assert norm(diag-parity*A*v/2)<1e-13*A
            assert abs(sum(diag[parity==1])-2*A*v)<1e-13*A
            for j in range(3):
                assert norm(diag.reshape((2,2,2)).sum(axis=j))<1e-13*A
            count+=1
    print(count,'eight-outcome contrasts and all proper marginals checked.')


if __name__=='__main__':
    certificate()
    check()
