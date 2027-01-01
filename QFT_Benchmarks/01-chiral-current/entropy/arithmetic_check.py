"""Trace entropy, depth and correlations in the ATG arithmetic window."""
from math import lcm, log, log1p, sqrt
import csv
from pathlib import Path
import numpy as np
from scipy.special import entr

HERE=Path(__file__).resolve().parent


def shells(n):
    # Integrals of 1, exp(-s) and s on the window against ds dy.
    z=v=moment=0.
    level=1
    for j in range(1,n+1):
        level=lcm(level,j)
        width=log1p(1/j)
        z+=width/level
        v+=1/(j*(j+1)*level)
        moment+=width*(log(j)+width/2)/level
    return z,v,moment/z


def perturb(t,z,v,mean_s):
    # Multiply the arithmetic density h by 1+t*(1_{s < log 2} - p).
    # s is the positive ATG depth. The modular Hamiltonian uses -s.
    p=log(2)/z
    w=np.array([p,1-p])
    depth=np.array([log(2)/2,(mean_s-p*log(2)/2)/(1-p)])
    mult=1+t*np.array([1-p,-p])
    mass=w*mult
    dk=-t*p*(depth[0]-mean_s)
    d=mass@np.log(mult)
    s0=-(log(v/z)+mean_s)
    st=-mass@(np.log(mult)+log(v/z)+depth)
    np.testing.assert_allclose(d+st-s0,dk,atol=5.e-15,rtol=0.)
    return (t,st,st-s0,dk,d)


def correlated():
    # Two independent doubling blocks as reference. A kinematic comparison
    # only. No claim that the pure state is produced by the modular flow.
    p=np.array([2/3,1/3])
    q=np.kron(p,p)
    product=np.diag(q)
    pure=np.array([sqrt(p[0]),0.,0.,sqrt(p[1])])
    entangled=np.outer(pure,pure)
    classical=np.diag(np.diag(entangled))
    for name,rho in [('product',product),('diagonal',classical),('pure',entangled)]:
        for axes in [(0,2),(1,3)]:
            red=np.trace(rho.reshape(2,2,2,2),axis1=axes[0],axis2=axes[1])
            np.testing.assert_allclose(red,np.diag(p))
        x,u=np.linalg.eigh(rho)
        assert x.min() >= -1.e-15
        x=np.maximum(x,0)
        ds=entr(x).sum()-entr(q).sum()
        dk=-(np.diag(rho)-q)@np.log(q)
        d=-entr(x).sum()-np.log(q)@((u*u)@x)
        np.testing.assert_allclose([dk,d+ds],[0,0],atol=2.e-14)
        print(f"{name:10} Delta K {dk:.3g}   Delta S {ds:.11g}   D {d:.11g}")


def main():
    z,v,mean_s=shells(100)
    np.testing.assert_allclose(shells(60),(z,v,mean_s),rtol=1.e-14)
    print(f"Z {z:.12g} V {v:.12g} mean arithmetic depth {mean_s:.12g}")
    print(f"Reference trace entropy {-log(v/z)-mean_s:.12g} nats")
    rows=[perturb(t,z,v,mean_s) for t in [-.1,-.01,-.001,0,.001,.01,.1]]
    with (HERE/'arithmetic.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['tilt','trace_entropy','change','delta_K','D'])
        w.writerows([[f'{n:.13g}' for n in row] for row in rows])
    slopes=(np.array(rows[4][2:])-rows[2][2:])/.002
    kprime=log(2)/z*(mean_s-log(2)/2)
    np.testing.assert_allclose(slopes,[kprime,kprime,0],atol=3.e-8,rtol=0)
    print(f"First law slope {kprime:.11g}, centered differences {slopes}")
    correlated()


if __name__=='__main__':
    main()
