"""Finite checks for 'Can the calibrated Dirac operator give a universal force?'
Python 3.10+, NumPy, SciPy. Optional --plot requires ReportLab.
All formulas use Lambda=1. Keep Python assertions enabled.
"""
from argparse import ArgumentParser
import csv
from math import gcd, lcm, log, log1p, pi, sqrt, exp
import numpy as np
from scipy.special import roots_legendre, gamma
from scipy.integrate import quad
from scipy.linalg import eigh, expm


def check(x,y,tol=3.e-11):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)


def table(name,header,rows):
    with open(name+'.csv','w',newline='') as file:
        w=csv.writer(file, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def rates():
    # The lcm lower bound in Foundations 40 makes the 200-term cutoff adequate.
    d=1
    a=[]
    for i in range(1,201):
        d=lcm(d,i)
        a.append(log1p(1/i)/d)
    return {p:sum(a[p-1:])/sum(a) for p in [2,3,5,7,11,13,17,19,23,29,31]}


def packets():
    # 1<q<=3, output test on 2<q'<=6. Common normalization cancels.
    rows=[]
    for limit in [128,512,2048,4096]:
        m=np.zeros((4,36))
        raw=np.zeros(3)
        for a in range(2,limit+1):
            b=np.arange((a+2)//3,a)
            b=b[np.gcd(b,a)==1]
            q=a/b
            m[(4*a-1)//limit]+=np.bincount(6*(a%6)+b%6,weights=q,minlength=36)
            ap=np.where(b%2==0,a,2*a)
            bp=np.where(b%2==0,b//2,b)
            height_step=(ap-1).astype(float)
            check(np.floor(np.log2(height_step))+1-(a-1).bit_length(),b%2)
            assert np.all(np.gcd(ap,bp)==1)
            overlap=sqrt(2)*q*(ap<=limit)
            raw+=[overlap.sum(),overlap[b%2==0].sum(),overlap[ap%4==0].sum()]
        raw/=m.sum()
        m/=m.sum()
        uniform=np.array([gcd(u,v,6)==1 for u in range(6) for v in range(6)]) /24
        target=np.outer(np.diff(np.linspace(0,1,5)**2),uniform)
        tv=np.abs(m-target).sum()/2
        rows.append([limit,tv,m[:2].sum(),*raw])
    assert tv<.002
    check(raw,[1/sqrt(2),sqrt(2)/3,1/(6*sqrt(2))],.001)
    # Certified recovery from powers on a finite collection of labels
    for h in range(2,401):
        n=512
        bits=(h**n-1).bit_length()
        assert (h-1)**n < 2**(bits-1) < h**n <= 2**bits < (h+1)**n
    table('packets','L joint_TV mass_below_half S2 S2_even_input_den S2_output_num_div4',rows)
    print('Last height window and three marked shift matrix elements:',np.asarray(rows[-1]))
    return rows


def finite_form(d,alpha):
    # Exact Galerkin energy for the listed primes on the mod-d cylinders.
    cells=[(a,b) for a in range(d) for b in range(d) if gcd(a,b,d)==1]
    label={x:i for i,x in enumerate(cells)}
    n=len(cells)
    form=np.zeros((n,n))
    def edge(x,y,c):
        i,j=label[x],label[y]
        if i!=j:
            form[i,i]+=c
            form[j,j]+=c
            form[i,j]-=c
            form[j,i]-=c
    for p,weight in alpha.items():
        for x in cells:
            for reverse in [False,True]:
                a,b=x[::-1] if reverse else x
                if d%p==0:
                    if b%p:
                        outputs=[((p*a%d,b),1.)]
                    else:
                        outputs=[((a,(b+i*d)//p),1/p) for i in range(p)]
                else:
                    outputs=[((p*a%d,b),p/(p+1)),((a,b*pow(p,-1,d)%d),1/(p+1))]
                for y,c in outputs:
                    edge(x,y[::-1] if reverse else y,c*weight)
    check(form.sum(axis=1),0)
    J=[label[(b,a)] for a,b in cells]
    check(form[np.ix_(J,J)],form)
    ev=np.linalg.eigvalsh(form)
    assert ev[0]>-1.e-11 and ev[1]>1.e-11
    return cells,form,ev


def cells_test(alpha):
    rows=[]
    chosen={p:alpha[p] for p in [2,3,5,7]}
    for d in [2,4,6,12]:
        cells,F,ev=finite_form(d,chosen)
        f=np.array([int(b%2==0) for a,b in cells])
        if d==4:
            check((F@f)[cells.index((1,2))],3*alpha[2])
            check((F@f)[cells.index((1,0))],0.)
        rows.append([d,len(cells),ev[1],ev[-1],f@F@f/len(cells)])
        check(rows[-1][-1],alpha[2]/2)
    table('residues','modulus dimension first_positive largest energy_even_den',rows)
    print('Galerkin forms at four residue levels:',np.asarray(rows))

def valuation(K,p,alpha):
    # K and -K denote entire tails. Edges use the exact boundary masses.
    k=np.arange(-K,K+1)
    prob=(p-1)/(p+1)*np.power(float(p),-np.abs(k))
    edge=alpha[p]*(prob[:-1]+prob[1:])
    prob[[0,-1]]*=p/(p-1)
    r=np.sqrt(prob)
    check(r@r,1.)
    gradient=np.diff(np.diag(1/r),axis=0)
    mat=gradient.T@(edge[:,None]*gradient)
    check(mat@r,0.)
    return k,r,mat


def potential(K,p,alpha,distances):
    k,r,F=valuation(K,p,alpha)
    f=r*(k>0)*(p+1)
    g=r*(k<0)*(p+1)
    e,v=eigh(F)
    check(e[0],0)
    assert e[1]>1.e-15
    e[0]=0.
    check(abs(v[:,0]@r),1.)
    a=v.T@f
    b=v.T@g
    out=[]
    for R in distances:
        radial=np.exp(-R*np.sqrt(e))-np.exp(-R*np.sqrt(1+e))
        out.append([R,(a*radial)@b,(a*radial)@a,1-exp(-R)])
    return np.array(out)


def far(alpha):
    R=np.geomspace(1/8,1024,209)
    m=potential(40,2,alpha,R)
    n=potential(24,2,alpha,R)
    y=potential(40,13,alpha,R)
    check(m[-1,1:],1.,1.e-10)
    print('Max absolute change of scaled responses for K=24 and K=40:',np.max(abs(n-m)))
    check(n,m,1.e-8)
    ysmall=potential(24,13,alpha,R)
    print('Prime 13 cutoff change:',np.max(abs(ysmall-y)))
    check(ysmall,y,1.e-8)
    rows=np.column_stack([m,y[:,1:3]])
    for i in [48,80,112,144,176,208]:
        print('R, cross and same at 2, uniform, cross and same at 13:',rows[i])
    table('potential','R cross2 same2 uniform cross13 same13',rows)
    # Check radial integration at positive and zero transverse spectral values.
    for dist in [.5,2.,8.,32.]:
        for x in [0.,.003,.2,1.]:
            direct=quad(lambda u:dist*u*exp(-dist*sqrt(u*u+x))/sqrt(u*u+x),0,1)[0]
            check(direct,exp(-dist*sqrt(x))-exp(-dist*sqrt(1+x)))
    return rows


def mass_tests():
    # Powers u^a with a=1 and 1/2. Also use a dyadic ladder.
    # The doubly infinite limit omits no visible terms at these distances.
    rows=[]
    for y in np.linspace(0,1,129):
        R=2**(7+y)
        scaled=R*sum(.375*(2.**(-j))*exp(-R*2.**(-j)) for j in range(92))
        continuous=-np.expm1(-R)
        half_power=4/R**2*(1-exp(-R)*(1+R+R*R/2))
        rows.append([y,R,scaled,continuous,half_power])
    a=np.array(rows)
    mean=.375/log(2)
    check(a[:-1,2].mean(),mean)
    check(np.fft.fft(a[:-1,2])[1]/128,mean*gamma(1-2j*pi/log(2)))
    print('Dyadic scaled minimum, mean and maximum:',min(a[:,2]),mean,max(a[:,2]))
    table('mass','log_phase R dyadic exact_height square_root_height',rows)
    return a


def area(alpha):
    # Integrate the heat response of noncommuting deformations with no spectral
    # replacement of the kernel. The two tails are counted in k=+/-16.
    k,r,F=valuation(16,2,alpha)
    j=3.*(k>0)
    test=np.column_stack([r*(k>0),r*(k<=0)])
    eps=.02
    rows=[]
    for c,d in [(0.,0.),(0.,1.),(1.,0.),(1.,1.),(2.,2.)]:
        h=np.exp(-eps*c*j)
        v=np.exp(eps*d*j)
        B=F/np.outer(h,h)
        assert np.linalg.norm(B@(r*h))<1.e-11
        expected=r*h*((r*r)@h)/((r*r)@(v*h*h))
        # Tangent prediction by symmetric difference in the exact formula.
        def predicted(step):
            x=np.exp(-step*c*j)
            return x*((r*r)@x)/((r*r)@(x*x*np.exp(step*d*j)))
        check((predicted(1.e-6)-predicted(-1.e-6))/2.e-6,-c*j-(d-c),1.e-8)
        for t in [10,100,1000,10000]:
            def integrate(n):
                x,w=roots_legendre(n)
                width=min(t,44)/2
                return sum(width*wt*(expm(-t*B-width*(s+1)*np.diag(v))@r) for s,wt in zip(x,w))
            approx=integrate(40)
            check(approx,integrate(56),1.e-9)
            vals=test.T@approx
            lim=test.T@expected
            rows.append([c,d,t,*vals,*lim])
        print('Area c,d and computed vs limiting cells:',c,d,vals,lim)
        assert np.max(np.abs(vals-lim)) < 1.e-5
        total=lim.sum()
        omega=(r*r)*h/((r*r)@h)
        # Two on/off profiles normalized to unit total in the deformed measure.
        f=(k>0)/sum(omega[k>0])
        g=(k<=0)/sum(omega[k<=0])
        tail=((r*r)@(h*f))*((r*r)@(h*g))/((r*r)@(h*h*v))
        check(tail,total)
    table('area','c d t area_on area_off limit_on limit_off',rows)
    return rows


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    alpha=rates()
    print('Source rates:',alpha)
    packets()
    cells_test(alpha)
    data=far(alpha)
    ripple=mass_tests()
    areas=area(alpha)
    if args.plot:
        from figures import draw
        draw(data,ripple,areas)
    print('All finite checks passed. The existence and limit statements use the analytic proofs.')
