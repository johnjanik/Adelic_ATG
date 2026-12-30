"""A three-level obstruction, an explicit sign filter, and a finite pulse check."""
from fractions import Fraction as F
from math import ceil, isqrt, gcd
import numpy as np
from source import q, PI, V, reference, ln, show, coupling
from locality import expi, err, write, fmt


def chain(i):
    # v1,v2 reciprocals of u between 8/9 and 1/q^2. u3 > (49/50)^2.
    m=ln(F(9,8)/q**2,i)*(1/q**2-F(8,9))*2*ln(F(50,49),i)
    return m*(6/PI[1-i]**2)**2/(400*441)**2/reference(i)


def witness():
    levels=[F(a,b) for a in range(1,442) if 441%a==0
            for b in range(1,401) if 400%b==0 and F(49,50)<F(a,b)<F(9,8)]
    assert sorted(levels)==[1,q,q*q] and F(49,50)**2/q**4>F(1,2)
    assert chain(0)>0
    print('Three-level component mass on explicit subrectangle',*show((chain(0),chain(1)),25))
    a,b=(float(coupling(x)[0]) for x in (q,q*q))
    H=np.array([[0,a,b],[a,0,a],[b,a,0]])
    m=np.array([1.,0.,-1.])
    assert np.allclose(H@m,-b*m)
    t=np.pi/(2*a)
    best=max(abs(expi(H,z)[1,0])**2 for z in np.linspace(0,2*t,401))
    assert best<=.5+1e-13
    print('Raw middle transfer on the three-level component at the doublet flip time',
          fmt(abs(expi(H,t)[1,0])**2))
    # Isolate just levels zero and one by pinching against the last level.
    G=H.copy()
    G[2,:]=G[:,2]=0
    Z=np.diag([1,1,-1])
    assert np.array_equal((H+Z@H@Z)/2,G)
    rows=[]
    for n in [1,2,4,8,16,32,64,128,256,512]:
        pulse=expi(H,t/(2*n))
        U=np.linalg.matrix_power(Z@pulse@Z@pulse,n)
        delta=err(U-expi(G,t))
        bound=t*t*err(H)**2/(2*n)
        assert delta<=bound+1e-10
        rows.append([n,fmt(delta),fmt(abs(U[1,0])**2),fmt(bound)])
    write('chain','cycles operator_error transfer_probability ceiling',rows)


def resource():
    s=PI[1]/(2*coupling(q)[0])
    M=F('.028')
    partial=2*sum(coupling(F(a,b))[1] for a in range(2,37)
                  for b in range(1,a) if gcd(a,b)==1)
    assert partial+1/(V[0]**3*36**2)<M
    rows=[]
    for tol in (F(1,10),F(1,100),F(1,1000),F(1,10**6)):
        N=1+isqrt(int(4*s/(V[0]**3*tol)))
        R=ceil(s*s*M*M/tol)
        period=4*ln(q*N,1)
        L=1<<(ceil(21*N*period)+1).bit_length()
        assert (L-1)>21*N*period and N>21
        tail=2*s/(V[0]**3*N*N)
        step=s*s*M*M/(2*R)
        assert tail+step<tol
        rows.append([str(tol),N,L,R,4*L*R,show((tail+step,tail+step),13)[1]])
    write('filter','tolerance height signs cycles_per_half total_pulses error_upper',rows)
    print('Directed uniform filter error verified at four tolerances.')


if __name__=='__main__':
    witness()
    resource()
