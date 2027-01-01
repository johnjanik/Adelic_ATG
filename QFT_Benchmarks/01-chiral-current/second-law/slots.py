"""One signal among reference slots. Evaluate state spectra before and after restriction."""
import csv
from pathlib import Path

import numpy as np
from scipy.special import entr, xlogy
from scipy.stats import binom
from blocks import TAU, SIGMA, entropy, samples, relative, delta_k

HERE = Path(__file__).parent


def average(signal, base, probabilities):
    """Explicitly forget which slot held the signal."""
    d = len(base)**len(probabilities)
    out = np.zeros((d, d), dtype=complex)
    for i, p in enumerate(probabilities):
        branch = np.array([[1.]])
        for j in range(len(probabilities)):
            branch = np.kron(branch, signal if i == j else base)
        out += p*branch
    return out


def rows():
    for name, _, ab in samples():
        if name not in ("mixed_A", "classical", "bell_mix", "B_only"):
            continue
        b = ab.reshape(2,2,2,2).trace(axis1=0, axis2=2)
        g = relative(ab,SIGMA)-relative(b,TAU)
        s = entropy(b)-entropy(TAU)-entropy(ab)+entropy(SIGMA)
        l = delta_k(ab,SIGMA)-delta_k(b,TAU)
        prev = 0.
        for n in [1, 2, 3, 4]:
            p = np.full(n,1/n)
            u = average(ab,SIGMA,p)
            v = average(b,TAU,p)
            # Trace out the first qubit of every slot, keeping the second.
            axes = list(range(0,2*n,2)) + list(range(1,2*n,2))
            w = u.reshape([2]*(4*n)).transpose(axes+[j+2*n for j in axes])
            np.testing.assert_allclose(w.reshape([2**n]*4).trace(axis1=0,axis2=2),v,atol=1.e-14)
            cu = entropy(u)-n*entropy(SIGMA)
            cv = entropy(v)-n*entropy(TAU)
            cn = cu-cv
            chi_m = entropy(u)-entropy(ab)-(n-1)*entropy(SIGMA)
            chi_n = entropy(v)-entropy(b)-(n-1)*entropy(TAU)
            gain = chi_m-chi_n
            assert min(gain-prev,g-gain,chi_n) > -2.e-13
            np.testing.assert_allclose([s+cn,g-gain],[gain,l-cn],atol=2.e-13,rtol=0.)
            yield (name,n,s,cn,gain,g,g-gain,chi_m,chi_n)
            prev=gain


def scalar_case(p, q, n):
    """One Bernoulli(p) signal hidden in n Bernoulli(q) slots.

    The likelihood ratio of each word depends only on its weight k.
    Compute the entropy excess directly as a difference of word entropies.
    """
    k = np.arange(n+1)
    w = binom.pmf(k,n,q)
    logq = k*np.log(q)+(n-k)*np.log1p(-q)
    ratio = (k/n)*(p/q)+(1-k/n)*((1-p)/(1-q))
    excess = -w@((ratio-1)*logq+xlogy(ratio,ratio))
    remainder = w@xlogy(ratio,ratio)
    return excess, remainder


def powers():
    p, q = .5, 1/3
    s = entr([q,1-q]).sum()-entr([p,1-p]).sum()
    l = (p-q)*np.log(2.)
    c = max(p/q,(1-p)/(1-q))
    for exponent in range(17):
        n = 2**exponent
        cn, r = scalar_case(p,q,n)
        bound = np.log1p((c-1)/n)
        assert 0 < r <= bound
        np.testing.assert_allclose(l-cn,r,atol=2.e-10,rtol=0.)
        yield (n,s,cn,s+cn,r,bound,n*r)


def common_shift(n):
    """Responses of n marker projectors on each side of a two-site cut."""
    a = np.eye(n)
    joint = a.T@a/n
    separate = np.outer(a.mean(axis=0),a.mean(axis=0))
    assert np.linalg.matrix_rank(joint) == n and np.linalg.matrix_rank(separate) == 1
    return np.trace(joint),np.trace(separate)


def write(name,header,data):
    with (HERE/name).open("w",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(header.split())
        for row in data:
            writer.writerow([f"{x:.12g}" if isinstance(x,(float,np.floating)) else x for x in row])


if __name__ == "__main__":
    write("slots.csv","state n matter correction gain limit remainder chi_M chi_N",rows())
    write("powers.csv","n matter correction gain remainder upper n_times_remainder",powers())
    for n in (2,4,8,16,32):
        print(f"{n} positions, marker agreement with common and independent shifts",*common_shift(n))
    print("All small density matrices and powers through 65536 passed.")
