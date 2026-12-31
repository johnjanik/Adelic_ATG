"""Four levels and three arithmetic factorizations of the flag frequency."""
from math import ceil
import csv
from energy import F, PI, lower, upper, v,w,c,d,q,write, coupling, mass
from budget import marked,budget,sqrt_lo
from stream import mp,run,ket,distance,decimal

s=140
eps=F(1,100)
a=(0,2,v)
b=(1,2,w)
e=(2,3,c)
f=(1,3,d)
t=F(1,2)
j=F(1,4)

# The flag is index 1. Energies of 0,1,2,3 are log(1,q,7/6,7/5).
levels=[1,q,v,v*c]
for g,h,z in (a,b,e,f):
    assert levels[g]*z==levels[h]
schemes={
    'two_forward': [(a,j),(b,-t)],
    'three_forward': [(a,j),(e,t),(f,-t)],
    'three_reset': [(a,t),(e,t),(f,-j),(e,-t),(a,-t)],
    'loop': [(a,t),(b,-j),(e,t),(f,-j),(e,-t),(a,-t)]
}


def price(label,seq):
    inputs=[(marked(z,s),abs(ang)) for (_,_,z),ang in seq]
    ns,cost=budget(inputs,eps)
    cs,cheap=budget(inputs,eps,True)
    sources=set(z for (_,_,z),_ in seq)
    minimum='-'
    if label!='loop':
        K=(1-2*eps)**2/(4*eps*(1-eps))
        minimum=ceil(K*sum(sqrt_lo(1/marked(z,s).f1) for z in sources)**2)
        assert minimum<=sum(ns)
    plan=[(*edge,ang,n) for (edge,ang),n in zip(seq,ns)]
    n=sum(ns)
    # Use the outward bounds already computed by energy.py.
    with open('energy.csv') as table:
        pulse=next(r for r in csv.DictReader(table) if r['s']=='140')
    lo,hi=F(pulse['cost_lo']),F(pulse['cost_hi'])
    row=[label,minimum,n,upper(cost,5),sum(cs),upper(cheap,5),
         lower(n*lo,2),upper(n*hi,2),upper((n+1)*PI[1]/4,3)]
    print(*row)
    return row,plan


def check(label,plan):
    rows=[]
    width=max(h+1 for _,h,*_ in plan)
    zs=sorted({z for g,h,z,t,n in plan})
    for test in ['positive','negative'] + ([] if label=='loop' else zs):
        mode={z:-1 for z in zs} if test=='negative' else ({} if test=='positive' else {test:0})
        out=run(plan,s,mode)
        if label=='loop':
            target=ket(int(test=='positive'),width)
            err=distance(out,target*target.T)
        elif test in zs and label.endswith('forward'):
            # The lower flag can be accompanied by a stranded helper.
            err=mp.sqrt(out[1,1]**2+out[1,0]**2)
        else:
            sign=int(test!='negative' or label.startswith('two'))*2-1
            target=(ket(0,width) if test in zs else
                    (ket(0,width)+sign*ket(1,width))/mp.sqrt(2))
            err=distance(out,target*target.T)
        assert err < decimal(eps)
        row=[label,test,*[mp.nstr(x,12) for x in (err,2*out[1,0],out[1,1],1-out[0,0]-out[1,1])]]
        rows.append(row)
        print(*row)
    return rows


def main():
    prices,results,links,marks=[],[],[],[]
    for z in (c,d):
        x=marked(z,s)
        row=[z,lower(mass(z)[0],18),lower(x.a0,20),upper(x.a1,20),
             lower(PI[0]/(2*coupling(z)[1]),9),upper(PI[1]/(2*coupling(z)[0]),9)]
        print('Extra marked cell',*row)
        marks.append(row)
    for label,seq in schemes.items():
        row,plan=price(label,seq)
        prices.append(row)
        for i,(g,h,z,turn,n) in enumerate(plan):
            links.append([label,i+1,g,h,z,turn,n])
        results.extend(check(label,plan))
    write('extra','z mass_lo mean_lo mean_hi first_zero_lo first_zero_hi',marks)
    write('paths','route n_lower n_sufficient marked_at_n cost_weighted_n marked_weighted full_lo full_hi duration_hi',prices)
    write('links','route step g h z angle_over_pi n',links)
    write('tests','route input_or_idle distance contrast flag helpers',results)


if __name__=='__main__':
    main()
