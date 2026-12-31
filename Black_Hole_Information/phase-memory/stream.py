"""High-precision propagation of the local register for very long streams."""
from functools import lru_cache
from mpmath import mp
from energy import q,r,u,v,w,mass,coupling,write
from budget import marked,budget,F

mp.dps=72
ZERO,Q,M=range(3)


def decimal(f):
    return mp.mpf(f.numerator)/f.denominator


def midpoint(pair):
    return decimal(sum(pair)/2)


@lru_cache(None)
def line(z,s):
    p=midpoint(mass(z))
    y=s*midpoint(coupling(z))
    gap=p*(decimal(z)-1)
    return p+gap*mp.sin(y)**2,p+gap*mp.cos(y)**2,gap*mp.sin(2*y)/2


def ket(i, width=3):
    e=mp.zeros(width,1)
    e[i]=1
    return e


def vec(X):
    return mp.matrix([X[i,j] for i in range(X.rows) for j in range(X.cols)])


def mat(x,width):
    return mp.matrix([[x[width*i+j] for j in range(width)] for i in range(width)])


def channel(g,h,low,high,a,theta,width=3):
    # Real frame with <lowering> = -i a. A spectator level is retained.
    c,b=mp.cos(theta),mp.sin(theta)
    V=ket(h,width)*ket(g,width).T
    I=mp.eye(width)
    G,H=V.T*V,V*V.T
    D=I+(c-1)*G
    E=I+(c-1)*H
    def step(R):
        return ((1-low-high)*R + high*(D*R*D+b*b*V*R*V.T)
                +low*(E*R*E+b*b*V.T*R*V)
                +b*a*(V*R*E-D*R*V+E*R*V.T-V.T*R*D))
    return mp.matrix([list(vec(step(ket(i,width)*ket(j,width).T))) for i in range(width)
                      for j in range(width)]).T


@lru_cache(None)
def powered(g,h,z,s,angle,n,mode,width):
    low,high,a=line(z,s*mode)
    theta=mp.pi*decimal(angle)/(n*line(z,s)[2])
    return channel(g,h,low,high,a,theta,width)**n


def distance(R,S):
    return sum(abs(x) for x in mp.eigsy(R-S,eigvals_only=True))/2


def run(plan,s,mode):
    width=max(3,1+max(max(g,h) for g,h,*_ in plan))
    y=vec(ket(ZERO,width)*ket(ZERO,width).T)
    for g,h,z,angle,n in plan:
        y=powered(g,h,z,s,angle,n,mode.get(z,1),width)*y
    out=mat(y,width)
    assert mp.norm(out-out.T)<mp.mpf('1e-41')
    assert abs(sum(out[i,i] for i in range(width))-1)<mp.mpf('1e-41')
    assert min(mp.eigsy(out,eigvals_only=True))>-mp.mpf('1e-41')
    return out


def schedule(s,alpha,beta,eps,close=False):
    calls=([(ZERO,M,alpha,F(1,2)),(Q,M,beta,F(-1,4)),(ZERO,M,alpha,F(-1,2))]
           if beta else [(ZERO,Q,q,F(1,4))])
    if close:
        calls.append((ZERO,Q,q,F(1,4)))
    ns,_=budget([(marked(z,s),abs(t)) for g,h,z,t in calls],eps)
    return [(g,h,z,t,n) for (g,h,z,t),n in zip(calls,ns)]


def report():
    s=140
    rows=[]
    eps=F(1,100)
    for a,b in [(q,None),(r,u),(v,w)]:
        plan=schedule(s,a,b,eps)
        count=sum(c[-1] for c in plan)
        for state,mode,sign in ([('both',{},1),('no_alpha',{a:0},0),('no_beta',{b:0},0),
                                 ('reversed',{a:-1,b:-1},1)] if b else
                                [('active',{},1),('idle',{q:0},0),('reversed',{q:-1},-1)]):
            R=run(plan,s,mode)
            target=(ket(ZERO)+sign*ket(Q))/mp.sqrt(1+sign**2)
            err=distance(R,target*target.T)
            assert err<decimal(eps)
            row=[str(a),str(b or '-'),state,count,*[mp.nstr(x,13) for x in
                 (err,2*R[Q,ZERO],R[Q,Q],R[M,M])]]
            rows.append(row)
            print(*row)
    write('output','alpha beta input n distance signed_contrast flag helper',rows)
    rows=[]
    for a,b in [(v,w),(r,u)]:
        plan=schedule(s,a,b,eps,True)
        count=sum(c[-1] for c in plan)
        for sign in [1,-1]:
            R=run(plan,s,{a:sign,b:sign,q:sign})
            err=distance(R,ket(int(sign>0))*ket(int(sign>0)).T)
            assert err<decimal(eps)
            row=[a,b,sign,count,mp.nstr(R[Q,Q],14),mp.nstr(err,14)]
            rows.append(row)
            print('Loop',*row)
    write('loop','alpha beta polarity n flag distance',rows)


def curve():
    s=140
    plan=schedule(s,q,None,F(1,100))
    n=plan[0][-1]
    rows=[]
    l,h,a=line(q,s)
    theta=mp.pi/(4*n*a)
    c,d=mp.cos(theta),mp.sin(theta)
    m=l+h
    step=mp.matrix([[1-m*(1-c),2*d*a,0],[-2*d*c*a,1-m*d*d,(l-h)*d*d],[0,0,1]])
    ini=mp.matrix([0,1,1])
    for i in range(101):
        j=n*i//100
        x,z,_=step**j*ini
        rows.append([i/100,mp.nstr(x,13),mp.nstr((1-z)/2,13)])
    R=run(plan,s,{})
    assert abs(2*R[Q,ZERO]-x)<mp.mpf('1e-41')
    write('progress','fraction contrast population',rows)
    # Asymptotic contrast at a fixed microscopic angle.
    b=2*a/m
    bias=(h-l)/m
    opt=mp.acos(1-b*b)
    steady=[]
    for j in range(161):
        t=opt*mp.power(10,mp.mpf(j-80)/20)
        x=-b*bias*mp.sin(t)/(1-(1-b*b)*mp.cos(t))
        if j==80:
            assert abs(x+bias/mp.sqrt(2-b*b))<mp.mpf('1e-55')
            print('Best steady magnitude and angle',mp.nstr(abs(x),13),mp.nstr(opt,13))
        steady.append([mp.nstr(t,12),mp.nstr(x,13)])
    write('steady','theta signed_contrast',steady)


if __name__=='__main__':
    report()
    curve()
