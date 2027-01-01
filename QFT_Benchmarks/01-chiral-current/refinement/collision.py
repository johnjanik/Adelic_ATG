"""A rank test at fixed format, and a refining counterexample to rate-only tests.

Aggregating over the binomial count avoids enumerating 2**n flag strings.
All products in the angle defect are exact integers. Take the logarithm
only after subtracting the nearly equal integer ranks.
"""
from itertools import product
from math import comb, log1p, log
from pathlib import Path
import csv
from fractions import Fraction

HERE=Path(__file__).resolve().parent


def ranks(m,r):
    a=sum(x*x for x in m)*sum(y*y for y in r)
    b=sum(x*y for x,y in zip(m,r))**2
    assert a-b==sum((m[i]*r[j]-m[j]*r[i])**2
                    for i in range(len(m)) for j in range(i))
    return a,b


def invisible(n,k):
    return min(n//2,max(0,3*k-2*n))


def relative_test():
    # Three reference spectra pulled back to the four common flags.
    ref=((4,2,2,1),(2,1,2,1),(1,1,1,1))
    common=(3,1,7,4)
    checked=0
    for x,y in ((0,1),(1,2),(0,2)):
        for power in (0,1,2):
            mx=[3*d*z**power for d,z in zip(common,ref[x])]
            my=[5*d*z**power for d,z in zip(common,ref[y])]
            u=[m*z for m,z in zip(my,ref[x])]
            v=[m*z for m,z in zip(mx,ref[y])]
            a,b=ranks(u,v)
            # The residual is constant over all point masses iff gain is one.
            residual={Fraction(i,j) for i,j in zip(u,v)}
            assert (a==b)==(len(residual)==1)==(power==1)
            if a==b:
                assert residual=={Fraction(5,3)}
            checked+=1
    print(f"{checked} relative rank tests, common label factors cancel at gain one")


def test_prefix():
    for n in range(256):
        for k in range(n+1):
            old=n-invisible(n,k)
            assert old>=n/2
            for j in (0,1):
                assert old<=n+1-invisible(n+1,k+j)
    for n in range(1,10):
        visible=[]
        # All records of length n. A full flag string and a fair tape prefix.
        for flag in product(range(2),repeat=n):
            k=flag.count(0)
            bits=n-invisible(n,k)
            visible.append(2**bits)
            if n>1:
                prev=n-1-invisible(n-1,flag[:-1].count(0))
                assert bits>=prev
        a,b=ranks(visible,[2**n]*len(visible))
        assert a>=b


def tower(n):
    hq=hp=sm=sm2=0
    for k in range(n+1):
        count=comb(n,k)
        h=invisible(n,k)
        size=1<<(n-h)
        sm+=count*size
        sm2+=count*size**2
        hq+=h*count
        hp+=h*count*7**k
    a=(1<<n)*sm2
    b=sm**2
    assert a>b
    gap=log1p((a-b)/b)/log(2)
    q=hq/(1<<n)
    p=hp/(8**n)
    return [n,gap,q/n,p/n,(q-p)/n]


def tests():
    r=(2,1)
    for m in ((1,1),(2,1),(4,1),(1,2)):
        a,b=ranks(m,r)
        print(f"Counts {m}, rank ratio {a}/{b}, price {log(a/b,2):.9f} bits")
    assert ranks((2,1),r)==(25,25)
    relative_test()
    test_prefix()
    data=[tower(2**k) for k in range(1,13)]
    for n,price,_,__,gap in data:
        if n in (16,64,256,1024,4096):
            print(f"{n:4} binary flags, collision price {price:.6g} bits, "
                  f"entropy difference {gap:.10g} bits per flag")
    assert data[-1][1]<1e-95 and abs(data[-1][-1]+.5)<1e-10
    return data


def rare(k):
    # One fixed likelihood tilt on the first flag. Hide k trailing bits if
    # first flag is zero and a separate fair threshold U is below theta_k.
    n=k*k
    precision=n.bit_length()-1
    theta=Fraction(((1<<precision)+k-1)//k,1<<precision)
    w=theta/2
    z=Fraction(1,1<<k)
    ratio=(1-w+w*z*z)/(1-w+w*z)**2
    return [n,k,float(theta),log1p(float(ratio-1))/log(2),float(-k*theta/4)]


def write(file,header,rows):
    with (HERE/file).open("w",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow(header.split())
        w.writerows([f"{x:.14g}" for x in row] for row in rows)


if __name__=="__main__":
    write("collision.csv","n price_bits reference_hidden_rate signal_hidden_rate excess_bits_per_flag",
          tests())
    data=[rare(2**i) for i in range(11)]
    assert all(r[-1]==-.25 for r in data)
    write("rare.csv","n hidden theta price_bits excess_bits",data)
