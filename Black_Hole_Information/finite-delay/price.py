"""Rational costs for the specified coherent binary gates at unit distance."""
from math import log2,log
from draw import V,Z
from energy import F,write


def rank(n,t):
    N=2**n
    cut=[(V[i]/Z[1-i])**2/t*N*N for i in range(2)]
    K=int(cut[0])
    assert K==int(cut[1])
    r=len({min(N,K//i) for i in range(1,N+1)})
    return K,r


def costs():
    rows=[]
    for n in [4,6,7,8,9,10,11,12,14,16,18]:
        a,r=rank(n,F(1))
        b,s=rank(n,F(3,2))
        rows.append([n,a,b,r,s,f'{log2(r):.9f}',f'{log2(s):.9f}',
                     f'{log2(r*s):.9f}',f'{2*log2(r*s):.9f}'])
    print('Eight bits',*rows[3])
    assert rows[3][1:5]==[25351,16900,121,129]
    write('prices','bits first_cut second_cut first_rank second_rank first second '
          'separate_amplitudes separate_densities',rows)
    # Distinct rows are separable by target-coordinate queries.
    for t in [F(1),F(3,2)]:
        K,r=rank(8,t)
        rows=sorted({min(256,K//i) for i in range(1,257)})
        # At column j=rows[k] this row has a flip iff its threshold >= j.
        assert len(rows)==r and min(rows)>0
        for l,h in enumerate(rows):
            for k,j in enumerate(rows):
                assert (j<=h)==(k<=l)
        for i in range(1,257):
            for j in range(1,257):
                v=int(i*j<=K)
                assert (v==1)==(j<=min(256,K//i))
                for bit in [0,1]:
                    assert ((bit^v)^v)==bit
    # Sufficient trial counts under independent repetition, per polarity.
    d=2.7e-14
    tagged=2*(4*1.341e-11+2*d/3)*log(20)/d**2
    pooled=2*log(20)/(.67e-9)**2
    print('Sufficient paired repetitions, tagged',f'{tagged:.6g}','pooled',f'{pooled:.6g}')
    assert tagged<4.42e17 and pooled<1.34e19


if __name__=='__main__':
    costs()
