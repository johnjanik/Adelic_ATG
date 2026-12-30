"""Sharp site coverage for the unlabelled mixture, checked by exact support sets."""
from itertools import combinations
from core import *


def check():
    rows=[]
    for k in range(1,7):
        for sites in combinations(range(6),k):
            mask=sum(1<<j for j in sites)
            # For different lists the sign average has magnitude 1 only on
            # a support entirely inside or outside the two words' difference.
            differences={a^b for a,b in combinations(words,2) if a^b!=63}
            assert (all(0<u&mask<mask for u in differences))==(k>=5)
            if k<5:
                i,j=[j for j in range(6) if j not in sites][:2]
                h=((1<<i)|(1<<j))>>1
                pi=row(5,h)
                assert not good(pi)
                assert all(((a^b)&mask)==0 for t,a in enumerate(words)
                           for q,b in enumerate(words) if pi[t]==pi[q])
                assert all(sign_test(pi,all_signs[j]) for j in sites)
                rows.append([' '.join(map(str,sites)),k,f'{h:05b}'])
            else:
                rows.append([' '.join(map(str,sites)),k,''])
    write('support','sites count five_pair_counterexample',rows)
    print('All 63 nonempty site sets checked. Exactly 7 meet every difference and its complement.')
    print('The other 56 sets each have an explicit reversible five-pair counterexample.')
    for r,H,pi in pairs():
        if r==4:
            assert all(sign_test(pi,s)==good(pi) for s in all_signs)
        else:
            assert all(good(pi)==all(sign_test(pi,b) for j,b in enumerate(all_signs) if j!=i)
                       for i in range(6))
    print('Every single site for four pairs and every five sites for five pairs detect all failures.')


if __name__=='__main__':
    check()
