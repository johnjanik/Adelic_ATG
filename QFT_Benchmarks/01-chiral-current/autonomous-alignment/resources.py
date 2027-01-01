"""Information and reservoir prices. Logs are in bits; contact times are dimensionless."""
from itertools import product, combinations
from math import comb, log2, sqrt
import numpy as np
from scipy.stats import binom
from scipy.special import gammaln
from dynamics import save, Q, V

X=1/81  # the earlier reachable calibration; a choice of pulse
LN2=np.log(2.)


def binary_h(t):
    if t==0. or t==1.:
        return 0.
    return -t*log2(t)-(1-t)*log2(1-t)


def price(n):
    idx=np.arange(n+1)
    prob=binom.pmf(idx,n,Q)
    support=np.abs(idx-n*Q)<=max(12,5*sqrt(n))
    k=idx[support]
    p=prob[support]
    assert abs(p.sum()-1)<2e-11
    p/=p.sum()
    j=k[:,None]
    def lc(a,b):
        return (gammaln(a+1)-gammaln(b+1)-gammaln(a-b+1))/LN2
    ln_f=lc(np.where(j>=k,j,n-j),abs(k-j))
    cost=lc(n,k)-ln_f
    assert cost.min()>-1.e-8
    mean=p@cost@p/n
    exact=log2(comb(n,n//2))/n
    assert mean<=min(exact,binary_h(Q))+1e-10
    return [n,mean,exact,binary_h(Q),n*log2(1-V)+log2(2-((1-2*V)/(1-V))**n)]


def resource_check():
    # Verify the entropy loss by enumeration, including the K randomness.
    for n in range(1,7):
        words=list(product((0,1),repeat=n))
        w=np.array([Q**sum(x)*(1-Q)**(n-sum(x)) for x in words])
        joint=np.zeros((2**n,2**n))
        for i,x in enumerate(words):
            for k in range(n+1):
                good=[l for l,z in enumerate(words) if sum(z)==k
                      and sum(a!=b for a,b in zip(x,z))==abs(sum(x)-k)]
                assert len(good)==comb(sum(x) if sum(x)>=k else n-sum(x),abs(sum(x)-k))
                joint[i,good]=w[i]*binom.pmf(k,n,Q)/len(good)
        np.testing.assert_allclose(joint.sum(axis=0),w,rtol=0,atol=2e-14)
        idx=joint>0
        mi=np.sum(joint[idx]*np.log2(joint[idx]/np.outer(w,w)[idx]))
        assert abs(mi/n-price(n)[1])<2e-13
    print("All terminal words through n=6 give the exact mean information cost")


def reservoir_map(k):
    # In the neutral sign basis, pair each majority-plus word with its complement.
    # U exchanges (bad,majority+) with (good,majority-) in an equal-energy sector.
    dim=2**k
    swap=np.eye(2*dim)
    mass=np.zeros(dim)
    u=(1+X)/2
    for i in range(dim):
        ones=i.bit_count()
        mass[i]=u**ones*(1-u)**(k-ones)
        if 2*ones>k:
            j=2*dim-1-i
            swap[[i,j]]=swap[[j,i]]
    assert np.array_equal(swap@swap,np.eye(len(swap)))
    forward=(swap[dim:,:dim]**2@mass).sum()
    reverse=(swap[:dim,dim:]**2@mass).sum()
    assert abs(reverse-binom.cdf(k//2,k,u))<1e-13
    assert abs(forward+reverse-1)<1e-13
    return reverse/forward


def contact_threshold(r):
    def back(k):  # odd = 2k+1
        e=binom.cdf(k,2*k+1,(1+X)/2)
        return e/(1-e)
    lo,hi=-1,1
    while back(hi)>r:
        hi*=2
    while lo+1<hi:
        mid=(lo+hi)//2
        if back(mid)>r:
            lo=mid
        else:
            hi=mid
    assert back(hi)<=r and (lo<0 or back(lo)>r)
    return [r,2*hi+1,back(hi)]


def spectrum(m,k,x):
    # Collective state of pulsed qubits at fixed total occupation.
    # The formula sums the eigenvalues of the subset inclusion Gram matrices.
    for a in range(min(k,m-k)+1):
        mult=comb(m,a)-(comb(m,a-1) if a else 0)
        eig=sum(x**(k-t)*(1-x)**t*comb(k-a,t-a)*comb(m-t-a,k-t)
                for t in range(a,k+1))/comb(m,k)
        yield mult,eig


def test_spectrum():
    for m in range(1,10):
        for k in range(m+1):
            words=list(map(set,combinations(range(m),k)))
            rho=np.array([[X**len(a-b) for b in words] for a in words])/len(words)
            eig=[y for d,y in spectrum(m,k,X) for _ in range(d)]
            np.testing.assert_allclose(np.linalg.eigvalsh(rho),sorted(eig),atol=2e-14,rtol=0)
            assert sorted(eig,reverse=True)==eig
    print("54 active occupation sectors checked against direct diagonalization")


def coherence(m,r,x):
    # Relative entropy to the dephased product after pinching by total occupation.
    ans=0.
    for k in range(m+1):
        dim=comb(m,k)
        vals=list(spectrum(m,k,x))
        assert abs(sum(d*l for d,l in vals)-1)<1.e-12
        ans+=binom.pmf(k,m,r)*sum(d*l*log2(dim*l) for d,l in vals)
    rtop=(1+sqrt((2*r-1)**2+4*r*(1-r)*x))/2
    limit=binary_h(r)-binary_h(rtop)
    assert -1e-11<=m*limit-ans<=log2(m+1)+1e-11
    return [m,r,x,ans/m,limit]


if __name__=="__main__":
    resource_check()
    costs=[price(2**i) for i in range(13)]
    save("memory.csv","n mean_bits_per_site exact_bits_per_site limiting_mean log2_blank_terminal",costs)
    for n,avg,exact,limit,_ in costs[::3]:
        print(f"n={n} mean {avg:.8f} exact {exact:.8f} bits per site")
    for k in (1,3,5,7):
        print(f"k={k} majority contact ratio {reservoir_map(k):.10g}")
    prices=[contact_threshold(r) for r in (0.5, .1, .01, .001, 1/1024, 1/1024**1.5, 1/1024**2)]
    save("contacts.csv","target_ratio accepted_pairs attained_ratio",prices)
    print("Majority contacts",[(v,k) for v,k,_ in prices])
    d=1-binary_h((1+X)/2)
    print(f"Ready pair resource {d:.12g} bits, m/N threshold {binary_h(Q)/d:.12g}")
    test_spectrum()
    data=[coherence(m,Q,X) for m in (1,2,4,8,16,32,64,128)]
    save("coherence.csv","m illustrative_upper_probability x bits_per_active_qubit limit",data)
    print("Illustrative active shell",data[-1])
    print(f"Weak pulse active threshold coefficient {binary_h(Q)/(2/3*2.941e-8):.12g}")
