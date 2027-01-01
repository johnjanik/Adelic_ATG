"""Independent continuum, arithmetic bandwidth and readout checks."""
from math import atan, comb, log, pi, sin
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_genlaguerre, expit, roots_legendre
from audit import save
from pulses import _PULSES, spectrum
from receiver import Settings, correlations, labels, relative_entropy


def calibrations():
    cases = [
        ("polynomial", lambda v: np.sqrt(105/(2*pi))*v**2*(1-v)**2,
         lambda v: 210*v**2*(1-v)**2*(1-2*v)**2, pi/3),
        ("sine", lambda v: np.sqrt(8/(5*pi**3))*np.sin(pi*v)**4,
         lambda v: 128/5*np.sin(pi*v)**6*np.cos(pi*v)**2, pi/3+133/(144*pi)),
    ]
    # Log odds is the interval coordinate. Evaluate transforms of f, not of the energy.
    z, dz = roots_legendre(640)
    t, dt = 22*z, 22*dz
    rows = []
    for name, profile, density, target in cases:
        energy = quad(density,0,1)[0]
        check = 2*pi*quad(lambda v: v*(1-v)*density(v),0,1)[0]
        np.testing.assert_allclose([energy,check],[1,target],rtol=1.e-12)
        for b in (1, 8, 32, 128):
            k,w = labels(128,b)
            # Use the symmetry around t=0.
            G = np.cos(k[:,None]*t)@(dt*profile(expit(t)))
            estimate = 2*pi*w@((k*G)**2)
            rows.append((name,b,check,estimate,target,abs(estimate-target)))
        assert abs(estimate-target)<2e-6
        print(f"{name} interval at 128 bins, measured {estimate:.10f} vs {target:.10f}")
    save("calibration","pulse bins spatial_value spectral_value target absolute_error",rows)


def primitive():
    total = count = 0
    for a in range(2,4097):
        b=np.arange(1,a)
        x=b[np.gcd(b,a)==1]/a
        k=-np.log(x)/(2*pi)
        G=np.sqrt(105/(2*pi))*(1+k*k)*pi*k/(6*np.sinh(pi*k))
        total += np.sum((k*G)**2/x)
        count += len(k)
    value=total/count
    assert count==5100019 and abs(value-.8101200750)<1.e-10
    print(f"Original primitive labels {count} polynomial coefficient {value:.10f}")
    kmax=log(4096)/(2*pi)
    floor=comb(126,63)/(2*sin(atan(kmax/2)))**126
    print(f"At height 4096, k_max={kmax:.8g}, 64-probe condition floor {floor:.6g}")
    assert floor > 2.e31


def means():
    # Independent current commutator in real space at a=1.
    def integrand(y,j):
        slope=sum(-a*(y-c)/s**2*np.exp(-.5*((y-c)/s)**2) for a,c,s in _PULSES)
        g=y*np.exp(-2*y)*eval_genlaguerre(j,1,4*y)/(j+1)
        return -2*pi*slope*g
    p=Settings()
    ids=(0,1,8,31,63)
    baseline=np.array([quad(integrand,0,24,args=(j,),epsabs=1e-13,epsrel=1e-12)[0]
                       for j in ids])
    rows=[]
    # For these first moments the Gaussian source suppresses the high-frequency tail.
    for b in (1,2,4,8,16,32,64,128):
        k,w=labels(128,b)
        _,m=correlations(k,w,spectrum,np.array([1.]),p.probes,p.decay)
        for j,x in zip(ids,baseline):
            rows.append((b,j,m[j,0],x,abs(m[j,0]-x)))
        if b==p.bins:
            with np.load("records.npz") as z:
                np.testing.assert_allclose(m[:,0],z["means"][:,200],atol=3e-13)
            print(f"At a=1, absolute mean errors in probes 0, 63 = "
                  f"{abs(m[0,0]-baseline[0]):.6g}, {abs(m[-1,0]-baseline[-1]):.6g}")
    save("means","bins probe arithmetic spatial absolute_error",rows)
    assert np.max(abs(m[list(ids),0]-baseline))<1e-5


def independent_modes():
    # One normalized ratio q contributes a thermal pair with [X,Y]=2i(1-1/q).
    # An amplitude z has relative entropy log(q) * (1-1/q) |z|^2.
    for q in (1.001,1.5,2.,1234.):
        v=1+1/q
        t=1-1/q
        c=np.array([[v,1j*t],[-1j*t,v]])
        z=.4-.6j
        m=2*t*np.array([[-z.imag],[z.real]])
        expected=log(q)*t*abs(z)**2
        np.testing.assert_allclose(relative_entropy(c,m,0), expected,rtol=1e-12)
    print("Four oscillator normalizations checked")


if __name__=="__main__":
    calibrations()
    primitive()
    means()
    independent_modes()
