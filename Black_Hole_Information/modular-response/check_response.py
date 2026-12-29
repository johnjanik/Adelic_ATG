"""Checks for the Adelic ATG modular response study, Python 3.10+, NumPy and SciPy.
Run in a writable folder. Add --plot to rebuild both vector figures with ReportLab.
The computations illustrate finite formulas. The operator limits use the proofs.
"""
from argparse import ArgumentParser
import csv
from math import pi, sqrt, log, exp, gcd, cosh, isclose
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm


def close(x,y,tol=2.e-9):
    if not isclose(x,y,rel_tol=tol,abs_tol=tol):
        raise ArithmeticError(f"Mismatch {x:.13g} and {y:.13g}")


def export(name,header,rows):
    with Path(name+".csv").open("w",newline="") as file:
        w=csv.writer(file, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def pulse(x):
    """Classical energy envelope for a normalized finite-smoothness test pulse."""
    return 128/5*np.sin(pi*x)**6*np.cos(pi*x)**2 if 0<=x<=1 else 0.


def D(c):
    if c>=1:
        return 0.
    return 2*pi*quad(lambda v:(v-c)*pulse(v),max(c,0),1,epsabs=1.e-13)[0]


def check_pulse():
    close(quad(pulse,0,1)[0],1)
    n=32768
    x=4*np.arange(n)/n
    derivative=np.where(x<=1,4*pi*sqrt(8/(5*pi**3))*np.sin(pi*x)**3*np.cos(pi*x),0.)
    xi=-4*np.fft.ifft(derivative)[1:n//2]
    energy=(pi/2)*np.vdot(xi,xi).real
    close(energy,1.)
    close(D(0),pi)
    close(D(-1)-D(0),2*pi*energy)
    rows=[]
    for i in range(-100,301):
        a=i/200
        eps=1.e-4
        d2=(-D(a+2*eps)+16*D(a+eps)-30*D(a)+16*D(a-eps)-D(a-2*eps))/(12*eps*eps)
        close(d2/(2*pi),pulse(a),3.e-7)
        rows.append((a,pulse(a),D(a),2*pi*(.5-a),d2/(2*pi)))
    export("pulse","cut energy_density relative_entropy full_modular_mean d2D_over_2pi",rows)
    print("Pulse normalization",energy)
    print("cut | right relative entropy | full modular mean")
    for c in [-1,0,.25,.5,.75,1,1.5]:
        print(f"{c:5.2f}    {D(c):.9f}   {2*pi*(.5-c):.9f}")
    return rows


def oscillator(n,t,ratio=1/3):
    # Exact unitaries on an n-dimensional truncation of an oscillator.
    # The logarithm is evaluated on the original full-rank thermal matrix.
    k=np.arange(n)
    p=ratio**k
    p/=sum(p)
    a=np.diag(np.sqrt(np.arange(1,n)),1)
    U=expm(t*(a.T-a))
    plus=(U*p)@U.T
    minus=(U.T*p)@U
    mixed=.5*(plus+minus)
    def rel(r):
        lam=np.linalg.eigvalsh(r)
        assert min(lam)>-1.e-13
        lam=lam[lam>0]
        return lam@np.log(lam)-np.diag(r)@np.log(p)
    ep=k@(np.diag(plus)-p)
    em=k@(np.diag(mixed)-p)
    close(ep,em)
    close(ep,t*t)
    dc,dm=rel(plus),rel(mixed)
    close(dc,-log(ratio)*ep)
    close(rel(minus),dc)
    assert -1.e-12<dm<dc
    return ep,dc,dm


def check_sign():
    rows=[]
    print("amplitude | added energy | coherent / energy | mixed / energy | mixed / energy^2")
    for t in [.32,.25,.16,.125,.08,.0625,.04,.03125,.02,.015625,.01,.0078125,.005]:
        e,c,m=oscillator(72,t)
        vals=oscillator(40,t)
        for u,v in zip(vals,(e,c,m)):
            close(u,v,1.e-12)
        # Positive coherent-state ensemble representation of the thermal state.
        # Mean occupation 1/2 gives variance 1/4 on the real amplitude.
        assert m <= cosh(4*t*t)-1+1.e-12
        rows.append((t,e,c,m,c/e,m/e,m/(e*e)))
        print(f"{t:.7f}  {e:.9f}    {c/e:.9f}   {m/e:.9f}     {m/(e*e):.7f}")
    export("sign","amplitude energy D_coherent D_mixed D_coherent_per_E D_mixed_per_E D_mixed_per_E2",rows)
    return rows


def check_areas():
    # B is the even numerator cylinder. Use a uniform pulse for the fraction,
    # then normalize a localized pulse to unit total energy before its amplitude.
    print("modulus | number of cells | even fraction")
    models=[]
    for d in [2,4,12,60,120]:
        cells=[(i,j) for i in range(d) for j in range(d) if gcd(i,j,d)==1]
        even=np.array([i%2==0 for i,j in cells],float)
        close(even.mean(),1/3)
        print(d,len(cells),even.mean())
        A0=6/pi**2
        E=.05**2
        for G in [0.,.05,.25,.5]:
            def area(a):
                return A0-4*G*D(a)*E*3*even
            assert area(-1).min()>0
            slope=(area(0)-area(-1)).mean()/(4*E*(D(-1)-D(0)))
            close(slope,G)
            if d==2:
                models.append((G,area(-1).mean(),area(0).mean(),slope))
            else:
                ref=next(row for row in models if row[0]==G)
                close(ref[1],area(-1).mean())
                close(ref[2],area(0).mean())
    export("areas","input_G area_at_minus1 area_at_0 inferred_G",models)
    print("Arbitrary assigned couplings recovered", [round(float(r[-1]),7) for r in models])


def step_basis():
    # Images of the three unit-total profiles 3*1_i in the spectral variable s.
    a=np.ones((3,4))
    a[:,1:]+=sqrt(4/3)*(3*np.eye(3)-1)
    np.testing.assert_allclose(a@a.T/4,3*np.eye(3),atol=1.e-12)
    np.testing.assert_allclose(a.mean(axis=0),1,atol=1.e-12)
    return a


def scaled_green(R,scale,A):
    # Each spectral bin [u,v] contributes exp(-scale*R*sqrt(u)) -
    # exp(-scale*R*sqrt(v)), divided by scale^2, to R times the response.
    grid=np.linspace(0,1,5)
    edges=np.exp(-scale*R*np.sqrt(grid))
    bits=(edges[:-1]-edges[1:])/scale**2
    return (A*bits)@A.T


def check_dynamics():
    # A positive transverse matrix compatible with flat cuts at each momentum.
    # Nonzero off-diagonal cell amplitudes break all-cut preservation.
    P0=np.full((3,3),1/3)
    L=P0+4*(np.eye(3)-P0)
    for p in [.7,1.,2.1]:
        Q=L/(4*p)
        H=p*np.eye(3)+Q
        K=p*np.eye(3)-Q
        np.testing.assert_allclose(H@H-K@K,L,atol=1.e-12)
        for z in [1+.01j,-1+.5j,3+1j]:
            assert np.linalg.norm(expm(-1j*L/(4*z)),ord=2) <= 1+1.e-13
    U=expm(-1j*L/4)
    assert abs(U[0,1])>.15
    flat_factor=abs(U[0,1])
    print("Nonzero cross-cell amplitude under flat-cut completion",flat_factor)
    A=step_basis()
    rows=[]
    print("R | R*cross response at scales 1 and 2 | R*gapped response | uniform continuum source")
    for R in [.125,.25,.5,1.,2.,3.,4.,6.,8.,10.,12.,16.,24.,32.,48.,64.,80.]:
        x=scaled_green(R,1.,A)
        y=scaled_green(R,2.,A)
        uniform=1-exp(-R)
        # Independent integration in sqrt(s) of the full cross-cell kernel.
        for scale,res in [(1.,x),(2.,y)]:
            for j in range(3):
                def f(u):
                    i=min(3,int(4*u*u))
                    return A[0,i]*A[j,i]*exp(-scale*R*u)*R/scale
                val=quad(f,0,1,points=[.5,sqrt(.5),sqrt(.75)],epsabs=1.e-12)[0]
                close(res[0,j],val)
            close(np.mean(res),(1-exp(-scale*R))/scale**2)
        # For the three-cell flat-cut matrix: eigenmasses 1 on constants,
        # 2 on their orthogonal complement. Different unit-total cells.
        gapped=R*(exp(-R)/2-exp(-2*R)/4)
        rows.append((R,x[0,1],y[0,1],gapped,uniform,x[0,0],y[0,0]))
        if R in [1,4,8,16,32,64]:
            print(f"{R:4g}   {x[0,1]:.9f}  {y[0,1]:.9f}  {gapped:.4g}  {uniform:.7f}")
    np.testing.assert_allclose(x,1.,atol=1.e-12,rtol=0)
    np.testing.assert_allclose(y,.25,atol=1.e-12,rtol=0)
    export("tails","distance R_cross_scale1 R_cross_scale2 R_gapped_cross R_uniform_scale1 R_same_scale1 R_same_scale2",rows)
    return rows


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--plot",action="store_true")
    args=parser.parse_args()
    a=check_pulse()
    check_sign()
    check_areas()
    c=check_dynamics()
    if args.plot:
        from figures import draw
        draw(a,c)
    print("All finite checks passed. No fit to a physical Newton constant was used.")
