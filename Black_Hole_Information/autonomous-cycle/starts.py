"""Directed arithmetic rates and minimal modular entropy for readable cyclic ticks."""
from pathlib import Path
import sys
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from itertools import product
from shared import write
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'local-flip'))
from source import q, isolated, first
from arithmetic import MASS, show

def runs(p,goal):
    # Strict comparison to the threshold on both sides of the proposed integer
    # using the alternating-free logarithmic series with an explicit remainder.
    with localcontext() as c:
        c.prec=42
        x=D(p.numerator)/D(p.denominator)
        return int(((1-D(goal)).ln()/(1-x).ln()).to_integral_value(rounding='ROUND_CEILING'))

def log_survival(p):
    s=sum(p**j/j for j in range(1,6))
    return s,s+p**6/(6*(1-p))

def counts():
    p=tuple((1+q)*isolated(i) for i in (0,1))
    print('Isolated pair per reference triple',*show(p,21))
    print('Full pair per reference triple',*show(tuple((1+q)*first(i) for i in (0,1)),21))
    from arithmetic import SCALE, primitive
    for g in ['0.5','0.9','0.99','0.999']:
        k=runs(p[0],g)
        left,right=(F(n,SCALE) for n in primitive(1/(1-F(g)),True))
        assert (k-1)*log_survival(p[1])[1]<left<right<k*log_survival(p[0])[0]
        print('Reach',g,'with',k,'candidate flags')
    # On each of the 80 input columns exactly four levels are upper.
    ref=tuple(1280*s**12 for s in MASS)
    joint=tuple(a*b for a,b in zip(ref,p))
    print('Twelve unrestricted reference inputs',*show(ref,48))
    print('Thirteen including one isolated pair',*show(joint,53))
    # Conservative constants from coherent-loading/orbit.py (the all-strength bound).
    pulsed=(80*(F('.99618')*MASS[0])**12*p[0],80*(F('2.03030')*MASS[1])**12*p[1])
    print('Pulsed input event, with isolated pair',*show(pulsed,53))
    assert 0<pulsed[0]<joint[0]<joint[1]<pulsed[1]
    print('Mean flags per first usable pair, approximately',f'{1/float(p[0]):.6f}')


def entropy():
    with localcontext() as c:
        c.prec=48
        w=(D(21)/20).ln()
        def gap(a):
            m=sum(a)*w/len(a)
            return (sum((k*w-m).exp() for k in a)/len(a)).ln()
        rows=[]
        for n in [2,4,8,16,32,64]:
            d=gap(range(n))
            rows.append([n,str(+d),str(D(n).ln()+d),str((2*D(n)).ln()+d)])
        write('entropy','ticks excess_nats minimum_nats with_memory_nats',rows)
        print('Eight-tick costs, in nats',*(str(D(v).quantize(D('0.0000000001'))) for v in rows[2][1:]))
        # One representative of each of the eight residues modulo eight.
        # Verify majorization over all nearby independent branch shifts.
        for choices in product([-1,0,1],repeat=8):
            a=sorted(k+8*r for k,r in enumerate(choices))
            assert all((8*sum(a[:j])-j*sum(a))<=8*sum(range(j))-j*28 for j in range(1,8))
        print('Checked centered majorization for 6561 branch choices.')

if __name__=='__main__':
    counts()
    entropy()
