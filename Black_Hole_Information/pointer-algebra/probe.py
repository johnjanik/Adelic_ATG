"""A preparation-based check of disturbance to the original auxiliary signals."""
import numpy as np
from blocks import codes, groups, partition, space, write, good
from motion import turn
from inclusions import weights


def probe(r,x):
    p=weights(r,x)
    signs=np.array([[(-1)**(z>>j&1) for j in range(r)] for z in space(r)])
    f=np.repeat(codes(r),4)
    bits=signs[f]
    P=np.array([p[np.arange(len(p))^z] for z in f])
    assert np.allclose(P@signs,x*bits)
    h=np.array([[int(a^b).bit_count() for a in f] for b in f])
    rows=[]
    for H in groups(r):
        pi=partition(codes(r),H)
        V=turn(x,pi)
        B=abs(V.T)**2
        output=B@P
        assert np.max(abs(output.mean(axis=0)-P.mean(axis=0)))<1.e-13
        score=np.sum(bits*(output@signs))/(80*r)
        penalty=np.sum(B*h)/(80*r)
        assert abs(x-score-2*x*penalty)<1.e-13
        # The root sum of squares of off-code blocks divided by sqrt(80).
        leak=np.sqrt(np.sum(B*(h>0))/80)
        assert leak**2 <= r*penalty+1.e-13
        assert good(pi)==bool(leak<1.e-9)
        rows.append([r,' '.join(format(hh,f'0{r}b') for hh in sorted(H)),
                     f'{x:.4g}',f'{score:.12g}',f'{penalty:.9g}',f'{leak:.9g}'])
    print(r,'bits, unchanged marginal in',len(rows),'cases, unchanged input correlation in',
          sum(float(q[-1])<1.e-9 for q in rows))
    return rows


if __name__=='__main__':
    write('probe','bits subgroup x correlation mean_flip_fraction leakage',
          probe(4,.2)+probe(5,.2))
