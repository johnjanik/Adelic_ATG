"""Independent checks of the proposal, current signs, masks and interpolation."""
from response import (F, V, Z, Path, argv, csv, np, coupling, library, histograms,
                      sample,extrema)
from math import log,exp,sqrt,gcd,lcm,factorial
from scipy.linalg import expm


def shell():
    # Unnormalized measure of the two domains on the log strip by direct
    # integration. No orbit generation or histogram weights are used.
    C=float((V[0]/Z[0])**2)
    L=[lcm(*range(1,i+1)) for i in range(41)]
    R=2.64
    def pos(x):
        return max(0.,x)**2/2
    def cells(a,b,z):
        # Source and target shells on the first and third arms.
        s=0.
        for k in range(int(z),3):
            lo,hi=log(max(z,k)),log(k+1.)
            for j in range(int(z*z),int(z*R)+1):
                left=log(max(1.,j/z**2))
                right=log((j+1)/z**2)
                def below(x):
                    return (pos(x-lo-left)-pos(x-hi-left)
                            -pos(x-lo-right)+pos(x-hi-right))
                quadrant=below(log(R))-below(log(1.5/C/z))
                s+=max(0.,quadrant)*gcd(b*b,L[j])/(L[j]*a*a*lcm(b,L[k]))
        # Split the middle trace arm at both families of breakpoints.
        idx=0
        u=z
        while u<40:
            i,j=int(u),int((u+1.e-11)/z)
            end=min(i+1,(j+1)*z)
            assert end>u
            idx+=(1/u-1/end)/lcm(L[i],b*L[j]//gcd(a,L[j]))
            u=end
        return idx*s

    base=0.
    estimate=0.
    remaining=0.
    for a in range(2,3001):
        for b in range(int(a/R)+1,int(a/1.46)+1):
            if gcd(a,b)>1: continue
            z=a/b
            m=lcm(b,L[int(z)])
            t=L[int(z*z)]
            cap=(log(R/z)**2-max(0.,log(1.5/(C*z*z)))**2)/2
            w=max(0.,cap)*gcd(t,b*b)/(z*m*m*t*a*a)
            if a<=512: base+=w
            if a<=320:
                x=cells(a,b,z)
                assert -1e-16<=x<=w+1e-16
                estimate+=x
            else: remaining+=w
    total=base+.25/512**2
    remaining+=.25/3000**2
    with open('moments.csv') as f:
        W=float(next(csv.DictReader(f))['mass'])
    assert abs(total/float(V[0]*Z[0]**2)-W)<2e-15
    with open('trials.csv') as f:
        rows=list(csv.DictReader(f))
    N=sum(int(r['proposals']) for r in rows)
    p=sum(int(r['eligible']) for r in rows)/N
    lo=estimate/total
    hi=(estimate+remaining)/total
    sig=sqrt(p*(1-p)/N)
    print('Two-endpoint domain fractions',f'{lo:.8f}',f'{hi:.8f}','observed',f'{p:.8f}',
          'standard error',f'{sig:.8f}')
    assert lo-5*sig<p<hi+5*sig
    assert N==100000000


def direct(d,g,low,high,s,t):
    def prob(x):
        w=expm(1j*x*g)
        rho=w@np.diag(d)@w.conj().T
        h=w@np.diag(np.log(d))@w.conj().T
        p=np.diag(low.astype(float))
        a=np.eye(len(d))-p
        disturbed=p@rho@p+a@rho@a
        u=expm(1j*t*h)
        return np.trace(np.diag(high)@u@disturbed@u.conj().T).real
    return (prob(s)-prob(-s))/(2*t)


def compare(directory):
    matrix=library(directory)
    stats,allkeys=histograms(directory)
    nmax=max(allkeys)
    print('Largest retained orbit',nmax,'positions')
    assert nmax>=3 and len(stats)==4
    count=0
    for n,keys in sorted(allkeys.items()):
        for key in sorted(keys)[:4]:
            pairs=np.array(key[:2*n]).reshape(1,n,2)
            codes=np.array(key[2*n:]).reshape(-1,n)
            k=codes[codes.sum(axis=1)>0][0]
            low,high=k==0,k==2
            assert low.any() and high.any()
            assert np.all(codes<=2)
            d=pairs[0,:,0]/pairs[0,:,1]
            g=matrix(pairs)[0]
            w,q=np.linalg.eigh(g)
            data=d[None],w[None],q[None],low[None],high[None]
            lower,upper=extrema(*data)
            for s,t in [(998.123,.11),(1001.801,.436)]:
                target=direct(d,g,low,high,s,t)
                other=sample(*data,[s],[t])[0,0,0]
                assert abs(other*high.sum()*sum(d[low])-target)<2e-11
                assert lower[0]-1e-12<other<upper[0]+1.e-12
                count+=1
    print('Direct dephasing and polynomial bounds checked',count,'times')
    # Independent interval and dense matrix formulas on the four positions.
    d=np.array([1.,1.2,1.5,1.8])
    k=np.array([[[1,1],[6,5],[3,2],[9,5]]])
    g=matrix(k)[0]
    with open('core.csv') as f:
        for r in csv.DictReader(f):
            t=int(r['eighths'])/8
            if t==0: continue
            x=direct(d,g,d<1.1,d>1.7,int(r['s']),t)
            assert float(r['lower'])-2e-13<x<float(r['upper'])+2e-13
    # A missing middle range does not generically kill the finite-time signal.
    k=(9,10,1,1,3,2,9,5,0,0,2,2,0,0,0,0)
    assert k in allkeys[4]
    d=np.array([.9,1.,1.5,1.8])
    g=matrix(np.array(k[:8]).reshape(1,4,2))[0]
    test=direct(d,g,d<1.4,d>1.4,1000,.5)
    assert abs(test)>1.e-12
    print('Complementary two-against-two contrast',f'{test:.12f}')


def constants():
    c=float((V[0]/Z[0])**2)
    assert 1/(c-2/256)<2.64 and 1.5*(1-2/256/c)>1.46
    assert .5*2.64*log(2.64/1.46)**2<.5
    assert .5*1.64*log(2.64)<.8 and 6*.0261<.157
    norm=sum(2*coupling(F(a,b))[1] for a in range(2,37)
             for b in range(1,a) if gcd(a,b)==1)+F(5,36**2)
    assert norm<F('.0261')
    assert .8*(2*.157**7/factorial(7)+13*2*.25**8/(9*factorial(8)))<2.e-9
    assert 40*exp(-12)<.00025
    with open('bounds.csv') as f:
        r=list(csv.DictReader(f))
        assert len(r)==20 and float(r[0]['lower'])>-3.36 and float(r[1]['upper'])<-.67
        assert all(float(t['upper'])<0 for t in r[2:])
    print('Uniform envelope and all fixed validation predictions passed.')


if __name__=='__main__':
    constants()
    shell()
    compare(Path(argv[1]).resolve())
