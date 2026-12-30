"""Prime support tests and all-time coherence bounds on unconditioned flag supplies."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod, lcm, gcd
from itertools import combinations
import csv
from source import reference, show
from arithmetic import SCALE, TAIL, LCM, DEPTH, primitive, joint, BASE


@lru_cache(None)
def arm(j,which,mod):
    # Require y in mod Zhat as well as source/target conditions.
    # All levels and all breakpoints are integral multiples of 1/4.
    steps=[F(1)]
    if which:
        steps.append(joint(F(2))[j])
    if which==2:
        steps.append(1/steps[1])
    lo,hi=F(0),TAIL
    for k in range(int(4*max(steps)),int(4*DEPTH*min(steps))):
        t,u=F(k,4),F(k+1,4)
        index=mod
        for d in steps:
            index=lcm(index,(d.denominator*LCM[int(t/d)])//gcd(d.numerator,LCM[int(t/d)]))
        a,b=primitive(t,j!=1),primitive(u,j!=1)
        lo+=F(b[0]-a[1],SCALE*index)
        hi+=F(b[1]-a[0],SCALE*index)
    return lo,hi


def subsets(ps):
    return [c for k in range(len(ps)+1) for c in combinations(ps,k)]


@lru_cache(None)
def inert(ps,which,i):
    # Simultaneously 0 valuation motion at every listed prime.
    two=third=0
    for s in subsets(ps):
        n=prod(s)
        h=i^(len(s)%2)
        sign=(-1)**len(s)
        two+=sign*arm(0,which,n)[h]*arm(1,which,n)[h]
        third+=sign*arm(2,which,n*n)[h]
    if i:
        assert min(two,third)>=0
    return max(0,two)*max(0,third)


def missing(ps,i):
    return inert(ps,0,i)/reference(i)


def conditional(ps,i):
    return (inert(ps,1,i)-inert(ps,2,1-i))/BASE[1-i]


def union(ps,n,i,original):
    total=F(0)
    for s in subsets(ps)[1:]:
        k=(len(s)+1)%2
        j=i^k
        v=missing(s,j)**n
        if original:
            v*=conditional(s,j)**12
        total+=(-1)**k*v
    return total


def main():
    ps=(2,3,5,7)
    for p in ps:
        a,b=[missing((p,),i) for i in (0,1)]
        print('Inert fresh mass at',p,*show((a,b),11))
    a,b=[conditional((7,),i) for i in (0,1)]
    assert F('.95')<a<b<1
    print('Inert conditional doubling mass at 7',*show((a,b),11))
    for i in (0,1):
        assert missing((),0)<=1<=missing((),1)
        assert conditional((),0)<=1<=conditional((),1)
        assert abs(conditional((2,),i))<F('1e-12')
    rows=[]
    for n in [0,1,2,4,8,12,16,32,64,100,128,256]:
        a,b=[union(ps,n,i,False) for i in (0,1)]
        c,d=[union((3,5,7),n,i,True) for i in (0,1)]
        assert 0<=a<=b<=1 and 0<=c<=d<=1
        # The Fourier bound needs no exact start. Recurrence uses an exact start.
        seven=conditional((7,),0)**12 * missing((7,),0)**n
        assert c/2<seven<d
        rows.append([n,*show((a,b),12),*show((c,d),12),show((c/2,c/2),12)[0],
                     show((seven,seven),12)[0]])
    with open('inert.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('fresh independent_lo independent_hi pooled_lo pooled_hi fourier_floor recurrence_floor'.split())
        w.writerows(rows)
    for precision in (100,1000,10**6):
        n=0
        while conditional((7,),0)**12 * missing((7,),0)**n>F(1,precision):
            n+=1
        print('Error 1/'+str(precision),'requires at least',n,'fresh triples by recurrence.')
    print('Inclusion-exclusion bounds for',len(rows),'supply sizes passed.')


if __name__=='__main__':
    main()
