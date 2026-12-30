"""Rigorous endpoint error for the local chain, with no floating point propagation."""
from fractions import Fraction as F
from math import factorial, isqrt
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'local-flip'))
from source import PI, show

N=1024
D=10**16
M=28

def root(r):
    return isqrt((r.numerator*D*D)//r.denominator)

def bounds():
    # cos(pi/4) and cos(pi/8) in rigorous intervals.
    a=root(F(1,2))
    b=root((1+F(a,D))/2)
    assert (b+2)**2>=(1+F(a+1,D))/2*D**2
    limits=[(D-b-2,D-b),(D-a-1,D-a),(D+a,D+a+1),(D+b,D+b+2)]
    zones=[]
    for j in range(N+1):
        test=2*D*j
        assert all(test<lo*N or test>hi*N for lo,hi in limits)
        zones.append(sum(test>hi*N for lo,hi in limits))
    assert zones==[4-z for z in zones[::-1]]
    return zones

def data():
    unit=int(PI[0]*D/N)
    assert unit+1>PI[1]*D/N
    edge=[]
    for j in range(1,N+1):
        m=F(j*(N+1-j),4*N*N)
        w=root(PI[0]**2*m)
        assert (w+1)**2>PI[1]**2*m*D**2
        edge.append(w)
    assert PI[1]*(N//2+1)/N+F(3,D)<2
    return ' '.join(map(str,[unit]+edge+bounds()))

def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    with TemporaryDirectory(dir='.') as directory:
        executable=Path(directory).resolve()/'sweep-integers'
        subprocess.run(['g++','-O3','-std=c++17','propagate.cpp','-o',str(executable)],check=True)
        data_out=subprocess.check_output([str(executable)],input=data(),text=True)
    values=[tuple(map(int,line.split())) for line in data_out.splitlines()]
    assert len(values)==4*(N+1)
    # B has at most 3 entries per row. Each differs by <1/D.
    assert 2*(N+1)<46**2
    err=N*((3*2+M*8*46)*F(1,D)+2*F(2**(M+1),factorial(M+1)))
    assert err<F('1.1e-9')
    print('Numerical propagation norm error below',show((err,err),14)[1])
    t=root(F(1,2))
    worst=F(0)
    for k,(re,im) in enumerate([(D,0),(0,D),(t,t),(-t,t)]):
        v=values[k*(N+1):(k+1)*(N+1)]
        sq=sum(x*x+y*y for x,y in v[:-1])+(v[-1][0]-re)**2+(v[-1][1]-im)**2
        lo=max(F(0),F(isqrt(sq)-2,D)-err)
        hi=F(isqrt(sq)+3,D)+err
        print('Initial level',k//2,'bright',k%2,'endpoint interval',*show((lo,hi),12))
        if k==1:
            # A matched memory gap reduces both bright inputs to this chain.
            assert hi<F('.002868')
        worst=max(worst,hi)
    assert worst<F('.00554')
    print('Full coherent endpoint operator error below 0.00554.')
    print('With equal gaps, the coherent endpoint operator error is below 0.002868.')

if __name__=='__main__':
    main()
