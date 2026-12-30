"""An attainable resonance at moderate arithmetic height. Directed bounds."""
from fractions import Fraction as F
from math import gcd, prod
from pulse import primitive, SCALE, BASE, LCM, show, coupling
from arithmetic import Q, measure, fraction, joint
from orbit import real_bounds

def tails(N):
    c,e,d=real_bounds()
    arms=[measure(i!=1,[q]) for i,q in enumerate(Q)]
    early=[]
    for k in [3,4,5]:
        # Real cut max(v1,v2)<k in the forward law.
        a=sum(F(primitive(F(j+1,j),True)[0],SCALE*LCM[j]) for j in range(2,k))
        b=sum(F(1,j*(j+1)*LCM[j]) for j in range(2,k))
        early.append(a*b/(arms[0][1]*arms[1][1]))
    # For b>N/2 on this cut, the two uniform digits share
    # b/gcd(b,L_{k-1}) > N/(2 L_{k-1}).
    ub=[min(F(1),F(1,max(1,N//(2*LCM[k-1])))) for k in [3,4,5]]+[F(1)]
    prob_b=1-sum((y-x)*v for x,y,v in zip(ub,ub[1:],early))
    # For a>N and 1<r<2 the third arm needs a^2 | 4 L_j k.
    # Use gcd(a^2,m)=sum_{d|m,d|a^2} phi(d), and a multiple of root(d).
    prob_a=F(1)
    for j in range(4,8):
        m=4*LCM[j]
        w=F(primitive(F(j+1,j),True)[0],SCALE*m)/arms[2][1]
        tail=F(0)
        for v in range(1,m+1):
            if m%v==0:
                r=next(i for i in range(1,v+1) if i*i%v==0)
                phi=sum(gcd(i,v)==1 for i in range(1,v+1))
                tail+=F(phi,r*r*max(1,N//r))*(1 if r<=N else 2)
        prob_a-=w*(1-min(F(1),tail))
    print('High denominator and square probabilities below',*(show((v,v))[1] for v in [prob_b,prob_a]))
    return c*(prob_a*prob_b+1/F(N)+1/F(N//2)),c*e/(N//2),c*d/N


def census(N):
    tail,extra,missing=tails(N)
    total=F(0)
    core=[F(2),F(3,2),F(4,3)]
    for n in range(2,N+1):
        for m in range(1,n):
            if gcd(n,m)!=1:
                continue
            r=F(n,m)
            if r not in core:
                p=fraction(r,False,False)[1]
                total+=p
                if r>2:
                    extra+=p*(r-2)
            p=fraction(1/r,False,False)[1]
            total+=p
            missing+=p*(1-1/r)
    print('Finite union, tail and total below',*(show((v,v))[1] for v in [total,tail,tail+total]))
    print('Mean excess and deficit below',*(show((v,v))[1] for v in [extra,missing]))
    return tail+total,extra,missing

def both():
    def on(back,i):
        return prod(measure(j!=1,[q,joint(F(3,2))[j],joint(F(4,3))[j]]+([1/q] if back else []))[i] for j,q in enumerate(Q))
    return ((on(False,0)-on(True,1))/BASE[1],(on(False,1)-on(True,0))/BASE[0])


def sample(ratios,s):
    from math import factorial
    # Round the Hermitian matrix sG entrywise to a common integer scale.
    scale=10**17
    m=150
    def entry(a,b):
        if a==b:
            return 0
        lo,hi=coupling(max(a/b,b/a))
        w=int(s*lo*scale)
        assert 0<=s*hi-F(w,scale)<F(1,10**14)
        return w
    H=[[entry(a,b) for b in ratios] for a in ratios]
    width=F(max(map(sum,H)),scale)
    assert width**(m+1)/factorial(m+1)<F(1,10**15)
    def pair(a,b):
        return sum(x*y for x,y in zip(a,b))
    n=len(H)
    def exp_row(index):
        f=[int(k==index) for k in range(n)]
        re=f.copy()
        im=[0]*n
        denom=1
        for k in range(1,m+1):
            f=[pair(row,f) for row in H]
            re=[a*k*scale+(1 if k%4==0 else -1 if k%4==2 else 0)*v for a,v in zip(re,f)]
            im=[a*k*scale+(1 if k%4==1 else -1 if k%4==3 else 0)*v for a,v in zip(im,f)]
            denom*=k*scale
        return [F(a,denom) for a in re],[F(a,denom) for a in im]
    a,b=exp_row(0)
    c,d=exp_row(1)
    x=sum(r*(h*i+j*k) for r,h,i,j,k in zip(ratios,a,c,b,d))
    y=sum(r*(j*i-h*k) for r,h,i,j,k in zip(ratios,a,c,b,d))
    # Exponential error < 5e-14. Conjugating the density costs < 1e-12.
    err=F(1,10**12)
    assert abs(x)+err<F('.048') and y-err>F('.16')
    return y-err


def core():
    p=fraction(F(3,2),False,False)
    q=fraction(F(4,3),False,False)
    both_low,both_high=both()
    masses=[1-p[1]-q[1]+both_low,p[0]-both_high,q[0]-both_high,both_low]
    mean=0
    for i,w in enumerate(masses):
        levels=[F(1),F(2)]+[r for j,r in enumerate([F(3,2),F(4,3)]) if (i>>j)&1]
        z=sample(levels,3290)
        print('Class',i,'mass and imaginary amplitude above',show((w,w),9)[0],show((z,z),9)[0])
        mean+=z*w
    print('Phase-free mean imaginary amplitude above',show((mean,mean))[0])
    assert mean>F('.3813')

def main():
    core()
    assert 1-(1-fraction(F(3,2),False,False)[1]-fraction(F(4,3),False,False)[1]+both()[0])<F('.351')
    bad,up,down=census(84)
    B,U,D=F('.1491'),F('.01801'),F('.00263')
    assert bad<B and up<U and down<D
    h=1-F('.9613')
    assert 2*h<F('.279')**2
    z=F('.3813')-h/2-F('.048')*F('.279')-B-(U+D)/2
    tr=3+F('.351')/2+B+2*U
    x=(2*z/tr)**2
    assert z>F('.189') and tr<F('3.37') and x>F('.0125')>F(1,81)
    print('Imaginary amplitude above',show((z,z),10)[0],'trace below',show((tr,tr),10)[1])
    print('x at strength 3290 above',show((x,x),10)[0])
    q=F(21,20)
    assert (1+F(3,81))/(1-F(1,81))==q
    print('Reachable mark',q,'coupling in',*show(coupling(q)))
    assert F('1e-6')<coupling(q)[0]

if __name__=='__main__':
    main()
