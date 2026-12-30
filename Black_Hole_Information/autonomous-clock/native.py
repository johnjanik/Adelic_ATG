"""Exact embeddings using the rational arrows and copies of the doubling mark."""
from fractions import Fraction as F
from math import comb, lcm, ceil
from common import *


def rectangle(q):
    # The two real coordinates lie in the indicated intervals.
    # The finite coordinates are multiples of the two integers N below.
    ratios=[q if a==0 else F(1) for row in ports for a in row]
    r=[F(80+i,80) for i in range(80)]
    s=[1/(y*u) for y,u in zip(ratios,r)]
    m=ceil(4*q)
    L=lcm(*range(1,m+1))
    N=[L*lcm(*(x.denominator for x in shifts)) for shifts in (r,s)]
    for shifts,v,lo,hi in [(r,N[0],F(1,4),F(201,800)),(s,N[1],F(1,2),F(3,4))]:
        assert all(1/F(m+1)<x*lo<x*hi<1 and (x*v)%L==0 for x in shifts+[F(1)])
    assert all(a*F(201,800)<b*F(1,4) for a,b in zip(r,r[1:]))
    assert all(a*b*y==1 for a,b,y in zip(r,s,ratios))
    return [[str(q),i,format(words[i//4],'06b'),ports[i//4][i%4],str(r[i]),str(s[i]),
             str(ratios[i]),*N] for i in range(n)]


def labels():
    # 8 copies permit a free ordering. 9 keep each six-bit control word.
    # 11 also keep a separate excitation for each physical nonpivot site.
    positions={j:[] for j in (8,9,11)}
    bright=[i for i in range(256) if i.bit_count()==3][:20]
    dark=[i for i in range(256) if i.bit_count()==4][:60]
    for k,(a,row) in enumerate(zip(words,ports)):
        for i,j in enumerate(row):
            positions[8].append(bright[k] if i==0 else dark[3*k+i-1])
            positions[9].append(a if i==0 else a|(1<<(5+i)))
            positions[11].append(a if j==0 else a|(1<<(5+j)))
    return positions


def check():
    assert not any(comb(m,k)>=20 and comb(m,k+1)>=60 for m in range(1,8) for k in range(m))
    assert not any(comb(m,k)>=1 and comb(m,k+1)>=3 for m in range(1,3) for k in range(m))
    v=np.array([1,-1,-1,-1])
    twice=2*np.eye(4,dtype=int)-np.outer(v,v)
    assert np.array_equal(twice@twice,4*np.eye(4))
    assert np.array_equal(twice[:,0],np.ones(4))
    # Normalize diag(2,1,1,1) by its mean 5/4. Then H diag H equals G.
    assert np.array_equal(twice@np.diag([2,1,1,1])@twice,4*np.eye(4)+np.ones((4,4)))
    assert np.array_equal(twice@np.diag([-1,1,1,1])@twice,4*np.eye(4)-2*np.ones((4,4)))
    out=[]
    for m,label in labels().items():
        assert len(set(label))==80 and max(label)<(1<<m)
        charges=[z.bit_count() for z in label]
        assert charges==[3,4,4,4]*20
        if m>8:
            assert [z&63 for z in label]==[w for w in words for _ in range(4)]
        mass=F(sum(1<<(m-w) for w in charges),3**m)
        print(m,'copies, conditional mass',mass,fmt(float(mass)))
        for i,u in enumerate(label):
            out.append([m,format(words[i//4],'06b'),ports[i//4][i%4],format(u,f'0{m}b'),charges[i]])
    write('codes','copies word energy_label binary_string occupation',out)
    print('8 is minimal for 20 and 60 levels at adjacent weights in a full binary register.')
    print('9 is minimal with six fixed balanced bits. All changes of basis checked over integers.')


if __name__=='__main__':
    check()
    a=[row for q in (F(2),F(3,2),F(7,3)) for row in rectangle(q)]
    write('arrows','ratio index word energy_label first second density_relative finite_first finite_second',a)
    print('240 pairs of rational arrows checked for disjoint ranges, membership and modular gap.')
