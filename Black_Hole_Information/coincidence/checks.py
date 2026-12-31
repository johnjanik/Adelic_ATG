"""Numerical checks for the coincidence study. Run from this directory."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
import math
from pathlib import Path
import sys
import numpy as np
from scipy.special import sici
from scipy.linalg import expm
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'fronts'))
import check_fronts as win


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def near(x, y, eps=1.e-10):
    require(abs(x-y) < eps*max(1.e-20, abs(x), abs(y)), (x, y))


def save(stem, header, rows):
    with open(stem+'.csv', 'w', newline='', encoding='utf8') as f:
        w=csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def gamma(r):
    require(1 < r < 5, 'illustrated ratios')
    h=win.mass(r)[0]
    g,m=win.mass(r*r)[:2]
    # gamma^2 = h^5 g^2 m / r^2
    p=[a**5*b**2*c/r**2 for a,b,c in zip(h,g,m)]
    require(0 < p[0] <= p[1] < p[0]*(1+Q(1,10**11)),'rate enclosure')
    return math.sqrt(float(sum(p)/2))


def rates():
    rows=[]
    for r in [Q(3,2),Q(4,3),Q(2),Q(3),Q(5,4),Q(9,8),Q(17,16),Q(65,64),
              Q(257,256),Q(1025,1024)]:
        c=gamma(r)
        H=r.numerator
        rows.append((str(r),H,f'{c:.12g}',f'{1/c:.12g}',f'{H**5.5*c:.9g}'))
    save('rates','label height rate reciprocal scaled',rows)
    print('Ten rates from the previous fixed-point shell enclosures.')
    print('Rates at 3/2, 4/3 and 257/256:',*(rows[j][2] for j in [0,1,8]))


def one_tag():
    # Independent finite matrix analogue. Only the selected tag contributes.
    # The finite graph is used for the selection and normalization identities.
    labs=[1,2,3,4,6,8,9,12]
    n=len(labs)
    tau=np.ones(n)/n
    psi=1/np.asarray(labs,dtype=float)
    psi/=psi.sum()
    @lru_cache(None)
    def W(r):
        return np.array([[int(i==r*j) for j in labs] for i in labs],dtype=float)
    def inner(y,x,law):
        return np.sum(law*np.diag(y.T@x))
    def normalize(X,law):
        return X/math.sqrt(inner(X,X,law))
    t=Q(3,2)
    marks=sorted({Q(i,j) for i in labs for j in labs})
    tags=[]
    for r in marks:
        if r!=1 and r*r in marks:
            h=inner(W(r),W(r),tau)
            h2=inner(W(r*r),W(r*r),tau)
            tags.append((r,h*h*h2))
    c=next(w for r,w in tags if r==t)
    H=inner(W(t),W(t),tau)
    M=inner(W(1/t**2),W(1/t**2),psi)
    count=0
    for q in marks:
        for r in marks:
            left=normalize(W(r),psi)
            right=normalize(W(q),psi)
            raw=sum(w*inner(left,W(a)@right,psi)*
                    inner(normalize(W(t),tau),W(a),tau)*
                    inner(normalize(W(1/t**2),psi),W(1/a**2),psi) for a,w in tags)
            pred=c*math.sqrt(H*M)*inner(left,W(t)@right,psi)
            near(raw,pred)
            if raw!=0:
                require(r==q*t,'degree')
                count+=1
    require(count>=3,'nonzero transitions')
    print(f'Finite independent tag check: {len(marks)**2} entries, {count} nonzero.')


def words():
    # Any shift in the illustrated finite band can be approximated using two marks.
    a,b=math.log(1.5),math.log(4/3)
    target=math.log(257/256)
    rows=[]
    for budget in [4,12,32,64,128,256,512,1024,2048,4096,8192,16384,32768]:
        # m up-steps times a and n down-steps times b. Include the identity word.
        err,m,n=min((abs(i*a-j*b-target), i, j) for i in range(budget+1)
                    for j in [min(budget-i, max(0, round((i*a-target)/b)))])
        i,j=m,n
        here=peak=0.
        while i or j:
            if (here<=0 and i) or not j:
                here+=a
                i-=1
            else:
                here-=b
                j-=1
            peak=max(peak,abs(here))
        require(peak<=max(a,b)+1.e-11,'balanced order')
        near(abs(here-target),err,2.e-8)
        rows.append((budget,m,n,m+n,f'{err/(2*math.pi):.11g}',f'{peak/(2*math.pi):.9f}'))
    save('words','budget up down length frequency_error max_prefix',rows)
    print('Approximation of 257/256 within 32768 steps:', rows[-1][4], 'in frequency.')

if __name__=='__main__':
    rates()
    one_tag()
    words()
