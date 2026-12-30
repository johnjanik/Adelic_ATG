"""A modular clock on the original 3/2 pairs and certified binomial tails."""
from math import pi, sin, ceil
from fractions import Fraction as F
from resources import r,q,V,Z,ln,PI,write,show,upper,lower,coupling


def cell(i):
    # Source of the conservation study, p. 20. Only two orbit labels occur.
    return ((ln(2,i)/3-ln(r,1-i)/6)*ln(F(4,3),i)*
            6/(36*V[1-i]*Z[1-i]**2*PI[1-i]**2))


def kl(x,y,i):
    # Binary divergence, increasing in x above y. Logs for ratios >= 1.
    if x<y:
        return kl(1-x,1-y,i)
    return x*ln(x/y,i)-(1-x)*ln((1-y)/(1-x),1-i)


def certificate():
    lo,hi=cell(0),cell(1)
    assert F('.001405')<lo<hi<F('.001406')
    s0,s1=coupling(r)
    s=(PI[0]/(4*s1),PI[1]/(4*s0))
    t=(PI[0]/ln(r,1),PI[1]/ln(r,0))
    print('Lower probability',*show((lo,hi),19))
    print('Timing strength',*show(s,12))
    print('Peak time',*show(t,12))
    print('Full period',*show((2*t[0],2*t[1]),12))
    assert (1-(PI[1]/10)**2)>F(7,8)
    d0=kl(21*lo/16,20*hi/16,0)
    d1=kl(22*hi/16,23*lo/16,0)
    c=min(d0,d1)
    print('False and miss exponents above',lower(d0,16),lower(d1,16))
    print('Restricted active entropy per record',*show((lo*ln(r,0)/4,hi*ln(r,1)/4),15))
    print('Receiver term uniform norm upper',upper(PI[1]*12*ln(r,1)/lo,8))
    print('Half-period / free quarter-turn',upper(2*t[1]*ln(q,1)/PI[0],9))
    rows=[]
    for tol in [F(1,10),F(1,100),F(1,1000),F(1,10000)]:
        # 4 exp(-n c/2) <= tol.
        n=ceil(2*ln(4/tol,1)/c)
        assert n*c>=2*ln(4/tol,1)
        # At arbitrary times the on/off ideal is replaced by a partial rotation.
        # Use twice as many units of precision, reserving half for entry.
        uniform=max(ceil(2*ln(4/tol,1)/d0),
                    ceil((2*PI[1]*24/lo/tol)**2*3*hi/2))
        entropy=upper(n*hi*ln(r,1)/4,6)
        reg=tol**2/4  # 4 exp(-n c) <= tol^2/4.
        if tol==F(1,100):
            angle=PI[1]/315
            visibility=1-angle**2/2
            assert n==6172221 and reg==F(1,40000)
            assert (1-reg)*visibility>F('.999925')
            assert reg+(1-visibility)/2<F('.000050')
            print('Lower-input interference above',lower((1-reg)*visibility),
                  'reduced error below',upper(reg+(1-visibility)/2))
        rows.append([float(tol),n,uniform,entropy,upper(reg)])
        print('Vector tolerance',float(tol),'plateaus',n,'throughout',uniform,'nats on plateaus below',entropy)
    write('counts','vector_tolerance endpoint_count all_times_count restricted_nats_upper reduced_plateau_bound',rows)
    return (lo+hi)/2


def smooth(x):
    z=max(0,min(1,x))
    return z*z*(3-2*z)


def profile(p):
    rows=[]
    p=float(p)
    for j in range(401):
        x=j/200
        rel=1+.5*sin(pi*x/2)**2
        switch=smooth(16*rel-21)
        flag=sin(pi*switch/2)**2
        rows.append([f'{x:.3f}',f'{rel:.10f}',f'{p*rel:.12f}',f'{switch:.10f}',f'{flag:.10f}'])
        if x<=.5 or x>=1.5:
            assert flag<1e-20
        if .8<=x<=1.2:
            assert flag==1
    write('clock','time_over_peak lower_over_reference probability response transfer',rows)


if __name__=='__main__':
    profile(certificate())
