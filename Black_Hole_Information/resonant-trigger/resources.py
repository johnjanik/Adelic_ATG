"""Certified resonances, source variance and isolated-cell phase resources."""
import csv
import sys
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'local-flip'))
from source import PI, q, ln, isolated
from arithmetic import V,Z,measure,coupling,over,show

if not __debug__:
    raise SystemExit('Run with Python assertions.')
r,u,v,w=F(3,2),F(10,7),F(7,6),F(10,9)
assert r/u==v/w==q
assert all((r**j)!=q for j in range(-24,25))


def write(name,columns,rows):
    with open(name+'.csv','w',newline='',encoding='utf8') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(columns.split())
        out.writerows(rows)


def upper(x,n=12):
    return show((F(0),x),n)[1]


def lower(x,n=12):
    return show((x,x),n)[0]


def margin():
    h=over(measure(False,[r]),V)
    mu=over(measure(True,[r]),Z)
    nu=over(measure(True,[r*r]),Z)
    lam=coupling(r)
    var=tuple(lam[i]**2*h[i]*mu[i]*nu[i]*(1+r)/r**2 for i in (0,1))
    bound=4*var[1]
    root=F(isqrt((bound*10**32)//1)+1,10**16)
    print('3/2 variance',*show(var,21))
    print('Contrast upper for d=2 and unit coupling',upper(root,16))
    print('Single-copy worst error lower',lower((1-root)/2,15))
    rows=[]
    for s in map(F,['.25','.1','.05','.01','.001']):
        # Necessary size for each testing error <= s. The overlap multiplies.
        y=1/(4*s*(1-s))
        x=1/(1-bound)
        n=ceil(ln(y,0)/ln(x,1))
        assert (n-1)*ln(x,1)<ln(y,0)<=ln(y,1)<n*ln(x,0)
        rows.append([str(float(s)),n])
        print('For errors at most',float(s),'at least',n,'independent starts')
    write('necessary','error independent_starts',rows)


def mass(t):
    if t==q:
        return tuple(isolated(i) for i in (0,1))
    a,b=t.numerator,t.denominator
    # Real box: 3/5 < x1,x2 < 1/t and 4/5 < x3 < 1.
    possible={F(i,j) for i in range(1,a+1) if a%i==0
              for j in range(1,b+1) if b%j==0
              and F(i,j)**2>F(4,5) and F(i,j)<F(5,3)}
    assert possible=={1,t},(t,possible)
    assert F(3,5)<1/t and F(4,5)/t**2>F(1,3)
    if t in [r,u]:
        assert 1/t**2<F(1,2)
        assert b%2==0 or t==u
    else:
        assert F(4,5)/t**2>F(1,2)
    return tuple(ln(F(5,3)/t,i)*(1/t-F(3,5))*ln(F(5,4),i)
                 *(6/PI[1-i]**2)**2/(a*b)**2
                 /(V[1-i]*Z[1-i]**2)/(3 if t==u else 1) for i in (0,1))


def sine_lower(lo,hi):
    # Range of positive sin between endpoints in (0,pi).
    assert 0<lo<=hi<PI[0]
    x=min(lo,PI[0]-hi)
    assert 0<x<=PI[0]/2
    return x-x**3/6


def banks():
    rows=[]
    for z in [r,u,v,w,q]:
        mass0=mass(z)
        lam=coupling(z)
        lo,hi=12*lam[0],6580*lam[1]
        assert (hi>PI[0])==(z==r)
        if z==r:
            print('First 3/2 coherence zero',*show((PI[0]/(2*lam[1]),PI[1]/(2*lam[0])),8))
            continue
        a=mass0[0]*(z-1)*sine_lower(lo,hi)/2
        C=z*mass0[1]/a**2
        rows.append([str(z),'all',*show(mass0,19),lower(a,19),ceil(C)])
    # A separate common strength for the optional r,u spare banks only.
    for z in [r,u]:
        p=mass(z)
        lam=coupling(z)
        a=p[0]*(z-1)*sine_lower(280*lam[0],280*lam[1])/2
        C=z*p[1]/a**2
        rows.append([str(z),'140',*show(p,19),lower(a,19),ceil(C)])
    write('banks','ratio strength lower_mass_lo lower_mass_hi mean_lower C_upper',rows)
    for row in rows:
        print('Reference bank',row[0],row[1],'mean above',row[-2],'C below',row[-1])
    assert sum((int(x[-1]) for x in rows if x[0] in ['7/6','10/9']))<rows[3][-1]


def sizes():
    with open('banks.csv') as f:
        bank={row['ratio']:int(row['C_upper']) for row in csv.DictReader(f)}
    rows=[]
    for eps in [F(1,10),F(1,100),F(1,1000)]:
        for a,b in [('7/6','10/9'),('3/2','10/7'),('21/20',None)]:
            # Sufficient count, no optimization over allocations.
            m=ceil((24 if b else 8)*bank[a]/eps**2)
            n=ceil(24*bank[b]/eps**2) if b else 0
            delta=(1+F(bank[a],m))*(1+(F(bank[b],n) if b else 0))-1
            assert 8*delta<=eps**2
            rows.append([float(eps),a,b or '-',m,n,m+n])
    write('sizes','vector_error first second first_count second_count total',rows)


if __name__=='__main__':
    margin()
    banks()
    sizes()
