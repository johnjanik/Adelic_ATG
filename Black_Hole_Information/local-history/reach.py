"""Rational bounds for a missing input, graph reach and the flag speed limit."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import ceil, factorial
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase-return'))
from estimate import q,r,u,v,w,one_clock,PI,coupling,ln,write,upper,lower

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

T0=2*PI[0]/ln(q,1)
T1=2*PI[1]/ln(q,0)
t0,t1=3*T0/8,3*T1/8


def tail(k,J,t,R):
    x=2*k*J*t
    if x>=R+2:
        return F(1)
    return min(F(1),F(2,k)*x**(R+1)/factorial(R+1)/(1-x/(R+2)))


def radius(k,J,t,delta):
    R=0
    while tail(k,J,t,R)>delta:
        R+=1
    return R


def ball(D,R):
    return 1+D*sum((D-1)**j for j in range(R))


def cone():
    print('Period bounds',lower(T0),upper(T1))
    print('Read time bounds',lower(t0),upper(t1))
    delta=F(1,100)
    k=2
    J=F(224,10000)
    rows=[]
    for strength in [J,F(1,20),F(1,10),F(1,5)]:
        R=radius(k,strength,t1,delta)
        assert R==radius(k,strength,t0,delta)
        rows.append([float(strength),R,upper(tail(k,strength,t1,R)),ball(2,R),ball(3,R),ball(4,R)])
        print('J, radius, tail and degree 2,3,4 balls',*rows[-1])
    write('balls','strength radius tail_upper line degree3 degree4',rows)
    # p=.99 and hybrid loss <=.01 imply binary divergence d(.98||.01).
    budget=(98*ln(98,0)-2*ln(F(99,2),1))/100
    assert budget>F('4.41')
    print('Binary divergence above',lower(budget))
    rows=[]
    for z,fixed in [(r,True),(u,True),(v,False),(w,False),(q,False)]:
        p=one_clock(z,fixed)[1]
        a=min(F(1),(140 if fixed else 3290)*coupling(z)[1])
        tv=p*(z-1)*a
        entropy=tv*a*ln(z,1)
        n=ceil(budget/entropy)
        R=0
        while ball(3,R)<n:
            R+=1
        rate=ln(1+F(98,100)*k/(2*tv),0)/(2*k*t1)
        row=[z,'140' if fixed else '6 to 3290',upper(tv,19),upper(entropy,22),n,R,lower(rate,10)]
        rows.append(row)
        print('Ratio, strength, distance, entropy, copies, degree-3 radius and J lower',*row)
    write('reach','ratio strength distance_hi entropy_hi copies radius3 J_lo',rows)


def sine(x):
    assert 0<=x<=PI[1]/2
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(13))


def speed():
    rows=[]
    for g in [F('.0224'),F('.05'),F('.1'),F('.2'),F(1)]:
        if g*T0>=2*PI[1]:
            lo=(PI[0]-2)/(2*g*T1)
        else:
            assert g*T1<=2*PI[0]
            lo=F(1,4)-2*sine(g*T1/8)**2/(g*T0)
        rows.append([float(g),lower(lo),lower(PI[0]/(2*g))])
    write('speed','strength mean_absolute_error_lo perfect_rise_time_lo',rows)
    print('Mean error lower at .0224:',rows[0][1])


if __name__=='__main__':
    cone()
    speed()
