"""Directed certificates for the arithmetic clock and phase at return."""
import sys
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'resonant-trigger'))
from resources import PI, q, r, u, v, w, mass, coupling, ln, sine_lower, write, lower, upper

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")


def one_clock(z, fixed):
    p0,p1=mass(z)
    l,h=coupling(z)
    a,b=(140,140) if fixed else (6,3290)
    # sin is positive on each entire interval used below.
    s=sine_lower(2*a*l,2*b*h)
    mean=p0*(z-1)*s/2
    variance=(1+z)*p1/4
    return p0,p1,mean,variance


def counts():
    rows=[]
    systems=[('single',r,None,True),('dominant',r,u,True),
             ('uniform',v,w,False),('direct',q,None,False)]
    for label,alpha,beta,fixed in systems:
        if beta:
            assert alpha/beta==q
        data=[one_clock(z,fixed) for z in (alpha,beta) if z]
        for scale in [2,3,4,5,6]:
            eps=F(1,10**scale)
            ns=[]
            for p0,p1,a,V in data:
                rad=eps*a/2
                n=ceil(80*(V+rad/3)/rad**2)
                assert n*rad**2>=80*(V+rad/3)
                ns.append(n)
            total=2*sum(ns)
            rows.append([label,str(alpha),str(beta or '-'),'140' if fixed else '6 to 3290',
                         str(float(eps)),ns[0],ns[-1] if beta else 0,total])
            if scale==4:
                print(label,'records at 1e-4:',total)
    write('counts','clock alpha beta strength epsilon per_alpha_component per_beta_component total',rows)
    rows=[]
    for z,fixed in ((r,True),(u,True),(v,False),(w,False),(q,False)):
        p0,p1,a,V=one_clock(z,fixed)
        rows.append([str(z),'140' if fixed else '6 to 3290',lower(p0,20),upper(p1,20),
                     lower(a,22),upper(V,20)])
    write('weights','ratio strength lower_mass_lo lower_mass_hi amplitude_lo variance_hi',rows)


def errors():
    # Square root of the exceptional spectral mass, via exp(40) lower sum.
    g=F(6,10**9)
    assert 8 < g*g*sum(F(40**j,factorial(j)) for j in range(111))
    pi=PI[1]
    idle=(4+2*pi)*g
    print("Idle vector error below",upper(idle,12))
    rows=[]
    for j in range(1,5):
        h=F(1,10**j)
        eps=h*h
        # On the good event each complex relative error is <= epsilon.
        assert 2*eps+eps**2 < 3*eps-(3*eps)**3/6
        assert h+3*eps < PI[0]/4
        sharp=idle+12*eps
        # Smooth gate agrees with sharp outside both enlarged edge regions.
        endpoint=idle+4*(h+3*eps)
        uniform=endpoint+3*pi*eps/(2*h)
        rows.append([str(float(eps)),str(float(h)),upper(sharp),upper(sharp**2,15),
                     upper(endpoint),upper(uniform)])
        if j==2:
            print('Sharp vector and population upper at 1e-4',upper(sharp),upper(sharp**2,15))
        if j==3:
            print('Smooth vector upper at 1e-6, all times',upper(uniform))
    write('errors','epsilon half_width sharp_vector sharp_wrong smooth_endpoint smooth_uniform',rows)


def timings():
    t0,t1=2*PI[0]/ln(q,1),2*PI[1]/ln(q,0)
    print('Beat period',lower(t0),upper(t1))
    step=(PI[0]*ln(q,0)/(2*ln(r,1)),PI[1]*ln(q,1)/(2*ln(r,0)))
    print('Single 3/2 angle',lower(step[0]),upper(step[1]))
    rows=[]
    for eps in map(F,['0.1','0.01','0.001','0.0001']):
        # k log(q)/log(r) near 1 mod 4. Integer grid of phase targets.
        for k in range(1,500001):
            d=4*round((k*float(step[0])/(float(PI[0])/2)-1)/4)+1
            a=k*step[0]-d*PI[1]/2
            b=k*step[1]-d*PI[0]/2
            assert -2*PI[0] < a <= b < 2*PI[0]
            if max(abs(a),abs(b))<eps:
                rows.append([str(float(eps)),k,(d-1)//4,lower(a,12),upper(b,12)])
                break
            assert a>eps or b < -eps
        else:
            raise AssertionError(eps)
    write('returns','angle_tolerance periods winding error_lo error_hi',rows)
    print('First ideal single-frequency approximations', [x[1] for x in rows])
    p=one_clock(r,True)[1]
    amplitude=(r-1)*p/2
    detuning=ln(r,0)-ln(q,1)
    R=4*amplitude**2/detuning**2
    # 1 - 1/sqrt(1+R) <= R/2 for R>=0.
    print('Unit linear contact, peak transfer and first angle below',upper(R,15),upper(PI[1]*R/2,15))
    print('Linear contact at unit strength, vector coefficient below',upper(2*PI[1]/detuning,8),'times sqrt(r p / n)')


if __name__=='__main__':
    counts()
    errors()
    timings()
