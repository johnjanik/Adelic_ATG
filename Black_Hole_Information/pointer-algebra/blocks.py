"""All translation subgroups of the four- and five-bit phase records.
Uses only integers. Run in the study directory with assertions enabled.
"""
import csv
from collections import Counter, defaultdict
from itertools import combinations

if not __debug__:
    raise SystemExit("Tests require assertions.")

words = tuple(sum(1 << j for j in A) for A in combinations(range(6), 3))
ports = tuple((0,) + tuple(j for j in range(1, 6) if (a >> j ^ a) & 1)
              for a in words)
labels = tuple(sorted(set(ports)))


def write(stem, header, rows):
    with open(stem + '.csv', 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def codes(r):
    assert r in (4, 5)
    if r == 5:
        return tuple(a >> 1 for a in words)
    return tuple(sum(1 << (j-1) for j in S if 0 < j <= 4) for S in ports)


def space(r):
    return range(2**r)


def groups(r):
    layer = {frozenset([0])}
    while layer:
        for H in sorted(layer, key=sorted):
            yield H
        layer = {H.union(h ^ a for a in H) for H in layer for h in space(r)
                 if h not in H}


def partition(f, H):
    return tuple(min(i ^ h for h in H) for i in f)


def good(pi):
    d = defaultdict(set)
    for k, S in zip(pi, ports):
        d[k].add(S)
    return all(len(v) == 1 for v in d.values())


def binary_tests(r, lattice, works):
    # Every Boolean event with a given period subspace is constant on its cosets.
    counts = {}
    for H in reversed(lattice):
        counts[H] = (1 << ((1 << r)//len(H))) - sum(
            n for K, n in counts.items() if H < K)
    assert sum(counts.values()) == 2**(2**r)
    if r == 4:
        # Directly count periods by testing the two halves of a bitset.
        tab = [sum(1 << a for a in space(r) if a & (1 << j) == 0)
               for j in range(r)]
        def translated(mask, h):
            for j, bottom in enumerate(tab):
                step = 1 << j
                if h & step:
                    mask = ((mask & bottom) << step) | ((mask >> step) & bottom)
            return mask
        direct = Counter(frozenset(h for h in space(r) if translated(m,h) == m)
                         for m in range(65536))
        assert direct == counts
    print(r, 'bits, binary events forcing the clock:',
          sum(v for k,v in counts.items() if works[k]), 'of', 2**(2**r))
    return counts


def run():
    assert len(words) == 20 and len(labels) == 10
    assert all((ports[i] == ports[j]) == (a == b or a ^ b == 63)
               for i,a in enumerate(words) for j,b in enumerate(words))
    rows, defects, histogram = [], [], []
    for r in (4,5):
        f = codes(r)
        assert len(set(f)) == (10 if r==4 else 20)
        assert {a ^ b for a in f for b in f} == set(space(r))
        cross = {f[i]^f[j] for i,j in combinations(range(20),2) if ports[i]!=ports[j]}
        allowed = set(space(r)) - cross
        assert allowed == ({0} if r==4 else {0,31})
        for h in space(r):
            collisions = [(i,j) for i,j in combinations(range(20),2) if f[i]^f[j]==h]
            bad = [(i,j) for i,j in collisions if ports[i]!=ports[j]]
            dist = min(((words[i]^words[j]).bit_count()//2 for i,j in bad),default='')
            defects.append([r,format(h,f'0{r}b'),len(collisions),len(bad),dist])
        lattice = list(groups(r))
        assert len(lattice) == (67 if r==4 else 374)
        works = {H:good(partition(f,H)) for H in lattice}
        assert all(v == (H <= allowed) for H,v in works.items())
        assert sum(works.values()) == (1 if r==4 else 2)
        counts=binary_tests(r,lattice,works)
        for H in lattice:
            pi=partition(f,H)
            record=' '.join(format(h,f'0{r}b') for h in sorted(H))
            scalar = sum(h.bit_count()==1 for h in H)
            is_product = len(H)==1<<scalar
            rows.append([r,len(H).bit_length()-1,record,len(set(pi)),
                         int(is_product),int(works[H]),counts[H]])
        for k in range(r+1):
            group=[H for H in lattice if len(H)==2**k]
            histogram.append([r,k,len(group),sum(works[h] for h in group),
                              sum(counts[h] for h in group)])
        print(r,'bits, subgroups:',len(lattice),'successful:',sum(works.values()))
    write('groups','bits rank subgroup word_blocks coordinate successful binary_events',rows)
    write('collisions','bits difference pairs cross_list_pairs closest_exchange',defects)
    write('counts','bits rank subgroups successful binary_events',histogram)


if __name__ == '__main__':
    run()
