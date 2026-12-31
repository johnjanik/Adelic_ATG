"""A signed loop and two q paths valid across the entire calibration bracket."""
from energy import F, v, c, e, y, q, PI, mass, coupling, lower, upper, write
from budget import budget,marked,sqrt_lo,ceil
from stream import mp, ket, run, decimal, distance
from math import prod

# The memory ratio is one of 1, q, 6/5, 7/5.
A,B,C,D = (0,2,c),(1,2,e),(2,3,v),(0,3,y)
levels=[1,q,c,y]
for g,h,z in [A,B,C,D]:
    assert levels[h]/levels[g]==z
t,j = F(1,2),F(1,4)
plans={
    'even':[(A,j),(B,-t)],
    'even_reset':[(A,t),(B,-j),(A,-t)],
    'odd':[(D,j),(C,-t),(B,-t)],
    'odd_reset':[(D,t),(C,-t),(B,-j),(C,t),(D,-t)],
    'polarity':[(A,j),(C,t),(D,j),(C,-t),(B,-t)],
}
delta=F(1,100)


def price(s,name,seq):
    data=[(marked(z,s),abs(turn)) for (_,_,z),turn in seq]
    n,cost=budget(data,delta)
    zs={z for (_,_,z),turn in seq}
    nmin='-'
    if name!='polarity':
        K=(1-2*delta)**2/(4*delta*(1-delta))
        nmin=ceil(K*sum(sqrt_lo(1/marked(z,s).f1) for z in zs)**2)
        assert nmin<=sum(n)
    row=[s or 'interval',name,nmin,sum(n),upper(cost,5)]
    return row,[(*edge,turn,k) for (edge,turn),k in zip(seq,n)]


def experiments(name,plan):
    width=1+max(h for _,h,*_ in plan)
    rows=[]
    for sign in [1,-1]:
        modes={z:sign for z in [v,c,e,y]}
        R=run(plan,140,modes)
        if name=='polarity':
            target=ket(int(sign>0),width)
        else:
            phase=(sign if 'odd' in name else 1)
            target=(ket(0,width)+phase*ket(1,width))/mp.sqrt(2)
        err=distance(R,target*target.T)
        assert err<decimal(delta)
        rows.append([name,sign,mp.nstr(2*R[1,0],13),mp.nstr(R[1,1],13),mp.nstr(err,13)])
    return rows


def main():
    inputs,prices,checks,counts=[],[],[],[]
    for z in (c,e,v,y):
        assert 3290*coupling(z)[1]<PI[0]/2
        r=marked(z,0)
        row=[z,lower(mass(z)[0],18),lower(r.a0,22),lower(PI[0]/(2*coupling(z)[1]),8)]
        inputs.append(row)
        print('Mark, mass, minimum amplitude and first zero bounds',*row)
    for s in [0,6,140,3290]:
        strength=prod(marked(z,s).a0 for z in (c,v,y))
        print('Loop imaginary part above',s or 'interval',lower(strength,36))
        for name,seq in plans.items():
            row,plan=price(s,name,seq)
            prices.append(row)
            counts.extend([[s or 'interval',name,i+1,g,h,z,t,n] for i,(g,h,z,t,n) in enumerate(plan)])
            if s in (0,140):
                print(*row)
            if s==140:
                checks.extend(experiments(name,plan))
    for row in checks:
        print('Benchmark',*row)
    write('signals','z mass_lo mean_lo first_zero_lo',inputs)
    write('universal','s route n_lower n_sufficient cost_at_n',prices)
    write('steps','s route step g h z angle_over_pi n',counts)
    write('polarity','route polarity contrast flag distance',checks)


if __name__=='__main__':
    main()
