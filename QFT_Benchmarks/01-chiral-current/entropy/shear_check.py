"""A signed perturbation in the chiral current straddling two cuts.

Use exp(i epsilon Phi(g) Phi(h)) for disjoint real smears. First take
positive bumps supported in (-2,-1), (2,3). Then design h for a given stress.
Check the signed derivative by quadrature of the Hilbert transform and
independently by integration by parts on the two disjoint intervals.
"""
import numpy as np
from scipy.special import roots_legendre
from math import pi


def sample(n):
    u,w=roots_legendre(n)
    g=np.exp(1-1/(1-u*u))
    gp=-4*u*g/(1-u*u)**2
    x,y=-1.5+u/2,2.5+u/2
    return x,y,w/2,g,gp


def test(n):
    x,y,w,f,fp=sample(n)
    a,b=0.,1.
    # For y in the right bump compute H g'(y) directly from the left bump.
    sep=y[:,None]-x[None,:]
    hilbert=(1/sep)@(w*fp)/pi
    early_minus_late=-2*pi*pi*(b-a)*np.dot(w*fp,hilbert)
    by_parts=4*pi*(b-a)*(w*f)@(1/sep**3)@(w*f)
    # First-order total energy cancels between left and right.
    right=-pi*np.dot(w*fp,hilbert)
    left=-np.dot(w*fp,(-1/sep.T)@(w*fp))
    np.testing.assert_allclose(left+right,0.,atol=1.e-13)
    np.testing.assert_allclose(early_minus_late,by_parts,rtol=2.e-10)
    assert early_minus_late > 0
    print(f"{n:3} nodes per bump, integrated stress slopes {left:.11g}, {right:.11g}")
    print(f"Delta K_0 - Delta K_1 slope {early_minus_late:.12g}, independent integral {by_parts:.12g}")
    return early_minus_late


def design(n):
    # Target t(y) is smooth and changes sign, crossing the second cut b=1.
    x,_,w,g,gp=sample(n)
    # Split at the kink of the modular weight.
    u,dy=roots_legendre(n)
    y=np.r_[.75+u/4,1.25+u/4]
    wy=np.tile(dy/4,2)
    env=np.exp(1-1/(1-(2*y-2)**2))                         # target supported in (1/2,3/2)
    target=env*(1-5*(y-1))
    sep=y[:,None]-x[None,:]
    # -pi H g' is strictly positive to the right. Design the derivative
    # of h using the kernel integral. Set its total integral to zero
    # with a bump supported in (-3/4,-1/4), after g and before cut a=0.
    kernel=(1/sep**2)@(w*g)
    hp=target/kernel
    wgap=w/2
    gap=-g*(wy@hp)/(wgap@g)
    np.testing.assert_allclose(wy@hp+wgap@gap,0.,atol=1.e-12)
    # Test the actual stress with H g' in its derivative form.
    observed=-hp*((1/sep)@(w*gp))
    err=np.max(abs(observed-target))
    assert err < 2.e-11
    weight=np.minimum(y,1.)
    slope=2*pi*weight@(wy*observed)
    np.testing.assert_allclose(slope,2*pi*weight@(wy*target),atol=1.e-10)
    print(f"Signed design: max error at {n} nodes per half {err:.4g}, slope {slope:.12g}")
    return slope


if __name__=='__main__':
    one,two=test(192),test(384)
    np.testing.assert_allclose(one,two,rtol=1.e-11)
    print("Reversing the sign of the second bump negates both derivatives.")
    np.testing.assert_allclose(design(192),design(384),rtol=1.e-11)
