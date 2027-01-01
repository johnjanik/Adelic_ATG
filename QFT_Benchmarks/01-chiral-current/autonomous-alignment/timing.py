"""Timing checks: independent pure death sums and critical limit integrals."""
from math import sqrt, log, exp, pi, erfc, isinf
import numpy as np
from scipy.integrate import quad
from dynamics import shell, finite, save, V


def limit(a,b):
    def density(d):
        return exp(-d*d/(4*V)-a*V/d)/sqrt(pi*V)
    val,err=quad(density,0 if isinf(b) else 1/(2*b),np.inf,
                 epsabs=2.e-12,epsrel=2.e-12)
    assert err<1.e-10
    if a==0:
        assert abs(val-erfc(1/(4*b*sqrt(V))))<1e-12
    return val


def times():
    for n in range(2,21):
        for j in range(1,n):
            for k in range(1,n):
                p,g=shell(n,j,k,0.)
                m=np.arange(1,len(p))
                holding=n/(m*(m+abs(j-k)))
                # Solve the two hitting-time equations independently.
                t=np.linalg.solve(-g[1:,1:],np.ones_like(m))
                t2=np.linalg.solve(-g[1:,1:],2*t)
                np.testing.assert_allclose(t,np.cumsum(holding),rtol=3e-14)
                np.testing.assert_allclose(t2-t*t,np.cumsum(holding**2),rtol=3e-14)
    print("All nontrivial pure-death sectors through n=20 verified")


if __name__=="__main__":
    times()
    rows=[]
    for a in (0,1):
        for b in (.25,.5,1,2,4):
            p=limit(a,b)
            row=[a,b,p]
            for n in (8,16,32,64):
                row.append(finite(n,a/n**1.5,b*sqrt(n)*log(n))[2])
            rows.append(row)
            if b==1:
                print(f"Completion a={a}, b=1: n=64 {row[-1]:.9f}, limit {p:.9f}")
    print(f"Completion a=1 at equilibrium: limit {limit(1,float('inf')):.9f}")
    save("timing.csv","a b limit n8 n16 n32 n64",rows)
