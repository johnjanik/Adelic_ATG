"""Finite-cycle entropy calculation on an arithmetic doubling block.

Evaluate the expectation of the cyclic permutation by summing the
permuted matrix entries of the tensor power, without diagonalization.
Use the spectrum only to check the result and grade the truncation.
"""
import csv
from math import comb, fsum, log
from pathlib import Path
import numpy as np
from scipy.special import entr


def cyclic(p,k):
    labels = np.arange(2**k,dtype=np.int64)[:,None]
    i = (labels >> np.arange(k)) & 1
    return p[i,np.roll(i,1,axis=1)].prod(axis=1).sum().real


def estimate(moments,m):
    # Expand Tr[p (I-p)^j] with alternating binomial coefficients.
    return fsum((-1)**k*comb(j,k)*moments[k]/j
                for j in range(1,m+1) for k in range(j+1))


def main():
    p=np.diag([2/3,1/3])
    u=np.array([[1,1j],[1j,1]])/np.sqrt(2)
    q=u@p@u.conj().T
    diagonal=np.diag(np.diag(q))
    rows=[]
    for label,r in [('reference',p),('rotated',q),('pinched',diagonal)]:
        values=np.linalg.eigvalsh(r)
        target=entr(values).sum()
        moments=[cyclic(r,k) for k in range(1,14)]
        assert np.max(abs(np.array(moments)-[sum(values**k) for k in range(1,14)])) < 2.e-15
        for m in (1,2,4,8,12):
            approx=estimate(moments,m)
            # The alternating coefficients for each moment have the same sign
            # over j. Omit the zeroth power, since the trace is known.
            gain=fsum((2**j-1)/j for j in range(1,m+1))
            error=target-approx
            assert 0 <= error <= 2/(m+1)
            rows.append((label,m,m+1,moments[1],approx,target,error,gain))
    with (Path(__file__).parent/'replica.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(('state','degree_m','max_copies','purity','S_est','S','gap','moment_error_gain'))
        for row in rows:
            w.writerow(list(row[:3])+[f'{x:.12g}' for x in row[3:]])
    np.testing.assert_allclose(rows[4][4],rows[9][4],atol=1.e-12,rtol=0.)
    print(f"Doubling block at m=12: estimated entropy {rows[9][4]:.10g} nats, "
          f"pinched {rows[-1][4]:.10g}, moment error gain {rows[-1][7]:.8g}")
    print(f"Exact entropy increase on pinching {log(2)-rows[9][5]:.10g} nats")


if __name__=='__main__':
    main()
