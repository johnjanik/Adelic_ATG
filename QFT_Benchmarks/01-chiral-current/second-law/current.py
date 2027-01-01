"""Nested probe algebras of the chiral current, not two translated probe grids.

Use compactly supported current smears f and -f' on each of two disjoint
intervals. The later observer drops the first oscillator. Entropies come
from symplectic spectra, modular means from reference Gibbs quadratic forms.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, solve_triangular
from scipy.special import entr, roots_legendre, spherical_jn

HERE = Path(__file__).parent
J = np.array([[0.,1.],[-1.,0.]])
STRENGTH = (-.02,-.005,-.001,-.0001,0.,.0001,.001,.005,.02)


def reference(n):
    # f(x)=(1-x^2)^4 on [-1,1]. Its Fourier transform is 768 j_4(p)/p^4.
    u,w = roots_legendre(n)
    f = (1-u*u)**4
    derivative = -8*u*(1-u*u)**3
    skew = np.pi*(w @ derivative**2)
    # Integrate on successive intervals of length pi with 20 nodes each.
    y,dy = roots_legendre(20)
    p = np.pi*(np.arange(n)[:,None]+(1+y)/2)
    spectrum = 768*spherical_jn(4,p)/p**4
    xx,pp = [np.sum(dy*np.pi/2*p**k*spectrum**2) for k in (1,3)]
    check = np.sum(dy*np.pi/2*p**2*spectrum**2)
    np.testing.assert_allclose(check,skew,rtol=1.e-11)
    nu = np.sqrt(xx*pp)/skew
    assert nu>1.
    scale = np.sqrt(nu/np.array([xx,pp]))
    # Centers at -1.25 and 1.25. Disjoint supports imply zero cross-commutator.
    tests = scale[:,None]*np.stack([f,-derivative])
    sep = 2.5+u[None,:]-u[:,None]
    cross = -(tests*w)@(1/sep**2)@(tests*w).T
    # Check the current kernel by moving derivatives onto the kernel.
    values = w*f
    alt = -np.outer(scale,scale)*np.array([[values@(1/sep**2)@values,
                                           -2*values@(1/sep**3)@values],
                                          [2*values@(1/sep**3)@values,
                                           -6*values@(1/sep**4)@values]])
    np.testing.assert_allclose(cross,alt,atol=1.e-12,rtol=0.)
    return np.block([[nu*np.eye(2),cross],[cross.T,nu*np.eye(2)]])


def gaussian(v,omega):
    r = solve_triangular(np.linalg.cholesky(v),np.eye(len(v)),lower=True)
    h = 1j*r@omega@r.T
    s,u = np.linalg.eigh((h+h.conj().T)/2)
    s = abs(s)
    assert min(s)>0 and max(s)<1
    n = (1/s-1)/2
    entropy = .5*(entr(n)-entr(n+1)).sum()
    gibbs = r.T@((u*(np.arctanh(s)/s))@u.conj().T).real@r
    return entropy,gibbs


def compare(v,omega,rho):
    s,k = gaussian(v,omega)
    ds = gaussian(rho,omega)[0]-s
    dk = .5*np.trace(k@(rho-v))
    return ds,dk,dk-ds


def run(v):
    omega = block_diag(J,J)
    rows = []
    for e in STRENGTH:
        # U = exp(i e X_A X_B), where [X_i,P_i]=2i.
        t = np.eye(4)
        t[1,2] = t[3,0] = 2*e
        np.testing.assert_allclose(t@omega@t.T,omega)
        updated = t@v@t.T
        sa,ka,da = compare(v,omega,updated)
        sb,kb,db = compare(v[2:,2:],J,updated[2:,2:])
        np.testing.assert_allclose(sa,0.,atol=7.e-14)
        assert da>=db-1.e-13 and db>=-1.e-13
        rows.append((e,sa,sb,ka,kb,da,db,sb-sa,ka-kb,da-db))
    z = np.array(rows)
    # First law and cancellation of the nonzero entropy slope.
    measured = (z[5]-z[3])/.0002
    nu = v[2,2]
    slope = 2*np.arctanh(1/nu)*v[0,3]
    np.testing.assert_allclose(measured[[7,8,9]],[slope,-slope,0.],atol=3.e-8)
    assert z[3,7]*z[5,7]<0
    print(f"Vacuum variance {nu:.12g}, X_A P_B covariance {v[0,3]:.12g}")
    print(f"Predicted matter slope {slope:.12g}, estimated {measured[7]:.12g}")
    print(f"Minimum corrected increment {z[:,9].min():.3g}")
    return rows


if __name__=="__main__":
    v = reference(256)
    np.testing.assert_allclose(v,reference(128),rtol=1.e-12,atol=1.e-13)
    rows=run(v)
    with (HERE/"current.csv").open("w",newline="") as out:
        w = csv.writer(out,lineterminator="\n")
        w.writerow("epsilon dS_M dS_N dK_M dK_N D_M D_N matter correction corrected".split())
        w.writerows([[f"{a:.12g}" for a in row] for row in rows])
