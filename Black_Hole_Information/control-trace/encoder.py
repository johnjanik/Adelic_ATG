"""A clean label register from five fixed-occupation spares. Exact integer tests."""
from itertools import combinations, product
from pathlib import Path
from math import comb
import csv
import numpy as np
import sympy as sp

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

words = list(combinations(range(6), 3))
labels = list(combinations(range(1, 6), 3))
swaps = list(combinations(range(1, 6), 2))
schedule = ((1, (3, 4)), (2, (3, 5)), (2, (2, 5)), (3, (1, 3)), (4, (1, 2)))


def write(name, header, rows):
    with open(name+'.csv','w',encoding='utf8',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def partners(A):
    return tuple(j for j in range(1,6) if (j in A) != (0 in A))


def perm(S, pair):
    i,j = pair
    return tuple(sorted(j if a==i else i if a==j else a for a in S))


def route(S, state=labels[0], gates=schedule):
    for j,pair in gates:
        if j in S:
            state = perm(state,pair)
    return state


def lower_bound():
    assert comb(5,3)==10 and 2**3<10
    # A four-swap solution would use four distinct controls. Relabel them 1,2,3,4.
    wins = 0
    for pairs in product(swaps,repeat=4):
        schedule4 = list(zip(range(1,5),pairs))
        if len({route(S,gates=schedule4) for S in labels}) == 10:
            wins += 1
    assert wins == 0
    print('All 10000 four-swap schedules with distinct comparisons fail.')


def exact():
    counts = [len({route(S,gates=schedule[:n]) for S in labels}) for n in range(6)]
    P = [route(S) for S in labels]
    assert set(P) == set(labels)
    assert [sum(partners(A)==S for A in words) for S in labels] == [2]*10
    rows, columns = [],[]
    for S in labels:
        paths = [route(S,gates=schedule[:i]) for i in range(6)]
        rows.append([''.join(map(str,q)) for q in [S]+paths])
        F = [route(S,state) for state in labels]
        assert sorted(F)==labels
        assert all(route(S,m,gates=schedule[::-1])==z for m,z in zip(F,labels))
        columns.append(np.eye(10,dtype=int)[:,[labels.index(u) for u in F]].ravel())
    assert sp.Matrix(np.stack(columns)).rank()==10
    write('routes','list ready after_1 after_2a after_2b after_3 after_4',rows)
    print('Distinct live spare words by step:',counts)
    print('All ten labels decoded and all 100 list and spare combinations reversed.')
    print('Grouped operator rank of the balanced encoder is ten.')


def shifts():
    out=[np.eye(8,dtype=int)]
    with (Path(__file__).resolve().parents[1]/'silence'/'shifts.csv').open() as f:
        for row in csv.DictReader(f):
            L=np.zeros((8,8),dtype=int)
            for b in range(8):
                v=row['start_'+str(b)]
                L[int(v[1:]),b] = 1 if v[0]=='+' else -1
            out.append(L)
    return out


def clean():
    L=shifts()
    # The processor is indexed by spare words alone. Its entries here are twice the gate.
    table={route(S):L[0]-sum(L[j] for j in S) for S in labels}
    for V in table.values():
        assert np.array_equal(V.T@V,4*L[0])
    G=[]
    for A in words:
        S=partners(A)
        code=route(S)
        reset=route(S,code,gates=schedule[::-1])
        assert reset==labels[0]
        U=table[code]
        assert np.array_equal(U,L[0]-sum(L[j] for j in S))
        G.append(U[:,0])
    G=np.stack(G)
    assert np.array_equal(G@G.T,[[1+len(set(partners(a))&set(partners(b)))
                                 for b in words] for a in words])
    assert np.all(G[:,0]==1)
    for j in range(1,6):
        assert np.array_equal(G[:,j],[-int(j in partners(a)) for a in words])
    print('All 160 word and pointer basis inputs match the direct signed gate after reset.')
    print('All 400 data matrix units have the predicted overlap. The silent Kraus operator is I/2.')


if __name__=='__main__':
    lower_bound()
    exact()
    clean()
