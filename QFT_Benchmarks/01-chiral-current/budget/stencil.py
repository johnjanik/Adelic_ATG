"""Exploratory readout after the locked sweep. No new source copies.

Compare two equivalent stencils under component rounding. The second
uses three numbers per probe per cut and assumes a common phase record.
"""
import numpy as np
from readout import reconstruct
from experiment import (CUTS, P, K, SHOTS, calibration, curvature, rounded,
                        invert, relative_entropy)
from grade import table, score, TRUE, DX


def stable(contrast, cal, bits):
    h = P.step
    c,analysis,trans = cal
    phases = invert(contrast).conj()[:,None]*trans[:,1:-1]
    b = 1j*np.sin(K*h)/h
    d = -4*np.sin(K*h/2)**2/h**2
    # Use the same unrounded phases for all three streams, with rounded multipliers.
    m,v,u = [(analysis@(phases*z[:,None])).imag for z in
             (np.ones_like(K),rounded(b,44),rounded(d,44))]
    if bits is not None:
        m,v,u = (rounded(x,bits) for x in (m,v,u))
    # D(x)=x^T H x. Use polarization for D(x+y)-D(x) without
    # subtracting two rounded costs or differencing neighboring cut samples.
    def quad(x):
        return relative_entropy(c,x,P.noise)
    def cross(x,y):
        return (quad(x+y)-quad(x-y))/4
    even = h*h*(cross(m,u)+quad(v)+h*h/4*quad(u))
    odd = 2*h*cross(m,v)+h**3*cross(v,u)
    return ((np.cosh(h/2)*even - np.sinh(h/2)*odd) /
            (2*np.pi*CUTS[1:-1]**2*np.sinh(h/2)*np.sinh(h)))


def main():
    gaps = np.diff(CUTS)
    factor = np.sum(1/gaps[:-1]+1/gaps[1:])/np.pi
    signs = (-1.)**np.arange(len(CUTS))
    np.testing.assert_allclose(abs(curvature(CUTS,signs))@DX,factor,rtol=1e-13)
    print(f"Exact weighted curvature gain from sup-norm cost errors {factor:.8f}")
    print(f"Smallest sampled energy {(TRUE@DX).min():.8f}")
    counts=np.load("counts.npz")["counts"]
    cal=calibration()
    raw=2*counts.astype(float)/SHOTS-1
    default=reconstruct(counts,SHOTS,cal,mean_bits=None)
    rows=[]
    for b in (None,12,16,20,24):
        est=np.empty_like(default)
        for i,j in np.ndindex(raw.shape[:2]):
            est[i,j]=stable(raw[i,j],cal,b)
        s=score(est)
        if b is None:
            err=np.max(abs(est-default))
            print(f"Peak change without stream rounding {err:.6g}")
            assert err < 5e-5
        rows.append(("raw" if b is None else b,np.median(s),s.max(),int((s<5).sum())))
        print("Three streams",*rows[-1])
    table("stencil","bits median_pct worst_pct under5",rows)


if __name__=="__main__":
    main()
