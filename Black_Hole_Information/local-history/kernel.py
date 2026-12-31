"""A prescribed arc approximated by finite harmonics, without a joint projection."""
from math import pi, sin, log, ceil
import numpy as np
from scipy.integrate import solve_ivp
from reach import F, ln, PI, upper, write

a,b=pi/2,pi
B=np.array([[1.,-1.],[-1.,1.]])/2
Q=np.diag([0.,1.])


def kernel(M,x):
    u=(x+pi)%(2*pi)-pi
    if abs(u)<1e-10:
        return M/(2*pi)
    return (sin(M*u/2)/sin(u/2))**2/(2*pi*M)


def harmonic(M,x):
    m=np.arange(1,M)
    coeff=(1-m/M)*(np.exp(-1j*m*a)-np.exp(-1j*m*b))/2
    return 2*np.real(coeff@np.exp(1j*m*x))


def wave(M,rate):
    def derivative(t,x):
        drive=pi*(kernel(M,t-a)-kernel(M,t-b))
        return 1j*(rate*Q+drive*B)@x
    sol=solve_ivp(derivative,(0,2*pi),[1.+0j,0j],method='DOP853',dense_output=True,
                  max_step=pi/(3*M),rtol=5e-12,atol=1e-13)
    assert sol.success
    t=np.linspace(0,2*pi,32769)
    y=sol.sol(t)
    assert np.max(abs(np.sum(abs(y)**2,axis=0)-1))<1e-9
    p=abs(y[1])**2
    # At the two step boundaries take the average of the one-sided discrepancies.
    target=((t>a)&(t<b)).astype(float)
    err=abs(p-target)
    err[[8192,16384]]=.5
    mae=np.trapezoid(err,t)/(2*pi)
    joint=np.linalg.norm(y[:,-1]-np.array([np.exp(1j*rate*(b-a)),0.]))
    return p,mae,joint,y[0,-1]


def bound(M):
    P=PI[1]
    l1=2*P*(ln(F(M),1)+F(1,2))/M
    endpoint=P/M+P*l1/2
    mean=P/(2*M)+(P+1)*l1/2
    return endpoint,mean


def main():
    results=[]
    curves=[]
    for M in [4,8,16,32,64,128,256]:
        for t in np.linspace(0,2*pi,49):
            assert abs(harmonic(M,t)-pi*(kernel(M,t-a)-kernel(M,t-b)))<1e-9
        for rate in [.5,1.]:
            p,avg,err,c=wave(M,rate)
            endpoint,mean=bound(M)
            assert err<float(endpoint) and avg<float(mean)
            results.append([M,rate,*[f'{x:.10f}' for x in [p[12288],avg,err,c.real,c.imag]],
                            upper(endpoint),upper(mean)])
            if rate==1 and M in [8,32,128]:
                curves.append(p[::32])
    write('smooth','M gap_ratio middle mean_error vector_error decoded_real decoded_imag endpoint_bound mean_bound',results)
    write('curves','fraction M8 M32 M128',
          [[f'{j/1024:.10f}',*[f'{row[j]:.10f}' for row in curves]] for j in range(1025)])
    print('343 harmonic expansions and 14 integrated trajectories passed.')
    M=16384
    e,h=bound(M)
    assert max(e,h)<F('.009')
    budget=F('.001')
    # At most 2 M normalized means. For variance ratio <=1/L,
    # (1+1/L)^(2M)-1 <= (2M/L)/(1-2M/L).
    L=ceil(4*M*(2*PI[1]*M/budget)**2)
    assert (2*PI[1]*M)**2*F(2*M,L-2*M)<=budget**2
    print('M=16384 upper bounds',upper(e,10),upper(h,10))
    print('Sufficient variance divisor L for additional .001 joint error',L)


if __name__=='__main__':
    main()
