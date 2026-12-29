"""Finite checks for the Adelic ATG horizon study. Python 3.10+, NumPy.
Use --plot to regenerate the vector plot with ReportLab.
Run in a writable directory. These checks do not establish the limit theorems.
"""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, exp, fsum, gcd, isclose, lcm, log, pi, sqrt
from pathlib import Path

import numpy as np


def close(x, y, tol=1e-10):
    if not isclose(x, y, rel_tol=tol, abs_tol=tol):
        raise ArithmeticError((x, y))


def primitive(n):
    return [(a, b) for a, b in product(range(n), repeat=2) if gcd(a,b,n)==1]


def count(n):
    ans = n*n
    for p in range(2, n+1):
        if n%p == 0 and all(p%d for d in range(2, int(sqrt(p))+1)):
            ans = ans//(p*p)*(p*p-1)
    return ans


def check_residues():
    for d, e in [(1,2),(2,4),(4,12),(6,30),(12,60),(12,120)]:
        lifts = Counter((a%d,b%d) for a,b in primitive(e))
        assert set(lifts) == set(primitive(d))
        assert set(lifts.values()) == {count(e)//count(d)}
        assert sum(lifts.values()) == count(e)
        assert len(lifts) == count(d)
    print("All primitive cylinder refinements checked.")
    print("modulus L, primitive count, cover cost, mass of even numerator")
    for n in [2,3,4,5,7,8,9,11,13]:
        L = lcm(*range(1,n+1))
        nr = count(L)
        assert nr%3 == 0
        print(L,nr,f"{nr/(L*L):.9f}",F(nr//3,nr))
    # Independent weighted count on primitive fractions, 1 < a/b <= 4.
    total, even = 0., 0.
    for a in range(2, 801):
        for b in range((a+3)//4, a):
            if gcd(a,b)==1:
                total += a/b
                if a%2==0:
                    even += a/b
    print("Finite height L=800, weighted even fraction",even/total)
    close(even/total, 1/3, 0.004)


def check_cuts():
    # Compact pulse f(x)=sin^4(pi*(x-1)) on [1,2]. Real-space derivative.
    # xi=-Fourier(f'), hence -i*d xi/dp=-Fourier(x f').
    # Integrate in p>0 by FFT. Negative Fourier convention uses conjugation.
    n = 65536
    x = np.arange(n)*4/n
    fp = np.where((x>1)&(x<2),4*pi*np.sin(pi*x)**3*np.cos(pi*x),0.)
    ft = lambda g: -4*np.fft.ifft(g)[1:n//2]
    xi, dxi = ft(fp), ft(x*fp)
    energy = (pi/2)*np.vdot(xi,xi).real
    close(energy, pi*np.dot(fp,fp)*4/n)
    base = 2*pi*(pi/2)*np.vdot(xi,dxi).real
    close(base, 2*pi*1.5*energy)
    rows=primitive(12)
    a=np.array([.05*(u%4) for u,v in rows])
    b=np.array([.07*(v%3) for u,v in rows])
    c=np.array([.5 if u%2==0 else 0 for u,v in rows])
    def response(cuts):
        return np.mean(base - 2*pi*energy*cuts)
    close(response(np.maximum(a,b))+response(np.minimum(a,b)),
          response(a)+response(b))
    ratio=(base-response(c))/(base-response(.5))
    close(ratio,1/3)
    print("Fourier energy and cut ratio",energy,ratio)


def shell_gamma(stop=96):
    L, v = 1, F(0)
    for m in range(1,stop+1):
        L=lcm(L,m)
        v+=F(1,m*(m+1)*L)
    tail=F(1,(stop+1)*L)
    assert tail < F(1,10**37)
    return float(1/(24*v*v))


GAMMA=shell_gamma()


def binary(x):
    return fsum(-p*log(p) for p in (x,1-x) if p>0)


def probe(j):
    b=sqrt(j*j+GAMMA**2*(1-j*j))
    return binary((1-b)/2)


def kerr(j):
    return (1+sqrt(1-j*j))/2


def entropy(a):
    evals=np.linalg.eigvalsh(a)
    assert evals.min() >= -1e-11
    close(evals.sum(),1)
    return fsum(-t*log(t) for t in evals if t>1e-15)


def gram(q,k):
    words=[sum(1<<i for i in t) for t in combinations(range(q),k)]
    return np.array([[GAMMA**((x^y).bit_count()) for y in words]
                     for x in words])/len(words)


def incidence_entropy(q,k):
    """Weight-k subset spectrum via expansion in inclusion matrices."""
    k=min(k,q-k)
    d=comb(q,k)
    z=GAMMA**2
    s, w=[],[]
    for i in range(k+1):
        r=comb(q,i)-(comb(q,i-1) if i else 0)
        b=fsum((comb(k-i,u-i)*comb(q-u-i,k-u))*(z**(k-u)*(1-z)**u)
               for u in range(i,k+1))
        w.append((r/d)*b)
        s.append(w[-1]*log(b))
    close(fsum(w),1)
    return log(d)-fsum(s)


def check_spin():
    plus=np.array([[1.,1.],[1.,1.]])/2
    for j in np.linspace(-1,1,201):
        v=np.sqrt([(1+j)/2,(1-j)/2])
        close(v@plus@v,kerr(j))
        close(entropy(np.outer(v,v)),0)
    print("Gamma and zero-imbalance nats", GAMMA,probe(0))
    print("j, Kerr, actual rate ratio, capacity ratio, actual nats, required nats")
    for j in (0,.2,.5,.6,.8,.96,.99,1):
        print(*(f"{x:.9f}" for x in (j,kerr(j),probe(j)/probe(0),
              binary((1-j)/2)/probe(0),probe(j),probe(0)*kerr(j))))
    for q in range(1,11):
        for k in range(q+1):
            s=entropy(gram(q,k))
            close(s,incidence_entropy(q,k))
            gap=q*probe(1-2*k/q)-s
            assert -1e-10<=gap<=q*binary(k/q)-log(comb(q,k))+1e-10
    print("Direct binary diagonalization for all weights through 10 passed.")
    print("q, k, S/q, limiting rate, per-site upper bound on error")
    data=[]
    for q in (10,20,40,100,200,400):
        for k in (q//2,q//4,q//10):
            s=incidence_entropy(q,k)
            v=probe(1-2*k/q)
            err=binary(k/q)-log(comb(q,k))/q
            assert -1e-10<=v-s/q<=err+1e-10
            data.append([q,k,1-2*k/q,s/q,v,err])
            if k==q//10:
                print(q,k,s/q,v,err)
    with Path("slices.csv").open("w",newline="") as f:
        w=csv.writer(f, lineterminator="\n")
        w.writerow(["q","k","imbalance","nats_per_record","asymptotic_rate","error_bound"])
        w.writerows(data)

def check_blocks():
    # Three charges, noncommuting state, nonorthogonal Gram vectors.
    vec=np.array([[1.,0.],[.6,.8],[0.,1.]])
    w=np.array([.5,.3,.2])
    rho=(np.sqrt(w)[:,None]*vec)
    rho=rho@rho.T
    for q in [2,3,4,5]:
        for m in range(1,2*q):
            a=m/q
            # Solve w1*y+2*w2*y^2=a*(w0+w1*y+w2*y^2).
            A,B,C=(2-a)*w[2],(1-a)*w[1],-a*w[0]
            y=(-B+sqrt(B*B-4*A*C))/(2*A)
            tilt=w*y**np.arange(3)
            tilt/=tilt.sum()
            close(tilt@np.arange(3),a)
            labels=np.array([z for z in product(range(3),repeat=q) if sum(z)==m])
            proj=np.prod(rho[labels[:,None,:],labels[None,:,:]],axis=-1)
            proj/=np.trace(proj)
            probs=tilt[labels].prod(axis=1)
            weight=probs.sum()
            vectors=np.array([tensor(vec[z])
                              for z in labels])
            sigma=(vectors.T*(probs/weight))@vectors
            close(entropy(sigma),entropy(proj))
            single=(vec.T*tilt)@vec
            vals,U=np.linalg.eigh(single)
            logs=(U*np.log(vals))@U.T
            marginal=(vec.T*np.bincount(labels[:,0],weights=probs/weight,
                                         minlength=3))@vec
            D=-entropy(sigma)-q*np.trace(marginal@logs)
            assert -1e-10<=D<=-log(weight)+1e-10
    print("All 24 three-charge examples passed.")


def tensor(vectors):
    product_vector=np.array([1.])
    for v in vectors:
        product_vector=np.kron(product_vector,v)
    return product_vector


def check_kerr():
    # Differentiate the area while holding the other physical charge fixed.
    for G in (.25,1.,3.5):
        for M in (1.,3.):
            def area(m,jphys):
                a=jphys/m
                r=G*m+sqrt((G*m)**2-a*a)
                return 4*pi*(r*r+a*a)
            for j in (-.96,-.8,0,.3,.8,.96):
                J=j*G*M*M
                z=sqrt(1-j*j)
                kappa=z/(2*G*M*(1+z))
                omega=j/(2*G*M*(1+z))
                close(area(M,J)/area(M,0),kerr(j))
                h=M*1e-6
                dM=(area(M+h,J)-area(M-h,J))/(2*h)
                h=G*M*M*1e-6
                dJ=(area(M,J+h)-area(M,J-h))/(2*h)
                close(kappa*dM/(8*pi),G,2e-8)
                close(-dJ/dM,omega,2e-8)
                close(dM/(4*G),2*pi/kappa,2e-8)
    print("36 Kerr first-law and coupling checks passed.")
    print("Spin 0.8, A/A_0 before and after conformal change",kerr(.8),
          kerr(.8)*(1+.8**2/4))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--plot",action="store_true")
    args=cli.parse_args()
    check_residues()
    check_cuts()
    check_spin()
    check_blocks()
    check_kerr()
    if args.plot:
        from chart import draw
        draw(probe,kerr)
