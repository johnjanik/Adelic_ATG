"""Four-port modular readout and simultaneous assembly on the eight signed starts."""
from itertools import combinations
from pathlib import Path
import csv
import numpy as np
import sympy as sp

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def write(name, header, rows):
    with open(name+'.csv', 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def words():
    return [frozenset(w) for w in combinations(range(6), 3)]


def ports(A):
    return (0,)+tuple(j for j in range(1, 6) if (0 in A) != (j in A))


def shifts():
    with (Path(__file__).resolve().parents[1]/'silence'/'shifts.csv').open() as f:
        out = [np.eye(8, dtype=int)]
        for row in csv.DictReader(f):
            L = np.zeros((8,8), dtype=int)
            for b in range(8):
                c = row['start_'+str(b)]
                L[int(c[1:]), b] = 1 if c[0] == '+' else -1
            out.append(L)
    return out


def spectral():
    x, c, s = sp.symbols('x c s', real=True)
    P = sp.ones(4)/4
    R = ((1-x)*sp.eye(4)+x*sp.ones(4))/4
    assert P*P == P and sp.simplify(R*P-(1+3*x)*P/4) == sp.zeros(4)
    assert sp.simplify(R*(sp.eye(4)-P)-(1-x)*(sp.eye(4)-P)/4) == sp.zeros(4)
    z = c+sp.I*s
    a, b = (3+z)/4, (z-1)/4
    def check(expr):
        assert sp.expand(expr).subs(s*s,1-c*c).expand() == 0
    q = (5+3*c)/8
    check(a*sp.conjugate(a)-q)
    check(b*sp.conjugate(b)-(1-q)/3)
    check(sp.conjugate(a)*b-(c-1)/8-sp.I*s/4)
    check(3*s*s/4-sp.Rational(16,3)*(1-q)*(q-sp.Rational(1,4)))
    print("Four-position eigenprojections, two amplitudes and sharp assembly defect verified.")


def assembly():
    L = shifts()
    masks = {ports(A)[1:] for A in words()}
    assert len(masks) == 10
    I = L[0]
    rows, unsigned = [], []
    for S in sorted(masks):
        K = sum(L[j] for j in S)
        W = I-K
        assert (K.T == -K).all() and (K@K == -3*I).all()
        assert (W.T@W == 4*I).all() and (W@W@W == -8*I).all()
        # Direct unsigned relabeling of the ready port at every origin.
        T = I-sum(abs(L[j]) for j in S)
        works = (T.T@T == 4*I).all()
        assert works == (S[0]^S[1]^S[2] == 0)
        unsigned.append(works)
        for r in range(8):
            E = np.column_stack([L[j][:,r] for j in (0,)+S])
            H2 = 2*I-E@np.ones((4,4),dtype=int)@E.T
            assert (H2@H2 == 4*I).all()
            assert (H2[:,r] == W[:,r]).all() and not (H2 == W).all()
        for j in S:
            B = set((0,)+S)
            overlap = B & {k^j for k in B}
            assert len(overlap) in (2,4)
            rows.append([''.join(map(str,S)),j,len(overlap),int(len(overlap)==2)])
    for j in range(1,6):
        assert sum(w[3] for w in rows if w[1] == j) >= 1
    assert sum(unsigned) == 2
    print('Only two lists admit the unsigned half-turn simultaneously at all starts.')
    write('supports','partners shift common_positions separates_two',rows)
    print('All 80 start and triple columns reproduced. One common order-six lift per triple.')


def samples():
    L = shifts()
    I = L[0]
    K = L[1]+L[2]+L[3]
    rows = []
    for t in np.linspace(0,1,101):
        z = np.exp(1j*np.pi*t)
        a,b = (3+z)/4,(z-1)/4
        U = a*I+b*K
        err = np.linalg.norm(U.conj().T@U-I,2)
        assert abs(err-np.sqrt(3)/2*abs(z.imag)) < 1.e-13
        if err < 1.e-14:
            err = 0.
        q = abs(a)**2
        rows.append([f'{v:.12g}' for v in (t,q,(1-q)*np.log2(5/3),err)])
    write('turn','fraction_of_half_turn q public_bits assembly_error',rows)
    print('101 modular phases checked against the operator norm formula.')


if __name__ == '__main__':
    spectral()
    assembly()
    samples()
