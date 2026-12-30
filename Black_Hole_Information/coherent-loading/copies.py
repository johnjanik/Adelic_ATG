"""Bound conditional loading error with fresh copies of the actual pulsed state."""
from fractions import Fraction as F
from math import gcd
from pulse import V, show, root_hi, coupling

def exp_upper(y):
    assert 0<=y<60
    s=v=F(1)
    for j in range(1,61):
        v*=y/j
        s+=v
    return s+v*y/61/(1-y/62)

def main():
    N=36
    g=F(0)
    for a in range(2,N+1):
        for b in range(1,a):
            if gcd(a,b)==1:
                t=F(a,b)
                f=coupling(t)[1]*(root_hi(t)+root_hi(1/t))
                g+=2*f*(t-1)/(t+1)
    upper=g+2/(V[0]**3*N**2)
    limit=F('.01461')
    assert upper<limit
    print('Upper bound on the reference-relative derivative:',show((upper,upper))[1])
    for n in (1,6,12,50,100):
        e=exp_upper(2*n*limit)
        err=1/(1+3*e)
        print('Copies',n,'conditional infidelity above',show((err,err),10)[0])
    for d in (100,1000,10**6):
        n=0
        while 1+3*exp_upper(2*(n+1)*limit)<d:
            n+=1
        print('Target infidelity 1/'+str(d),'requires at least',n+1,'copies for |s| <= 1.')

if __name__=='__main__':
    main()
