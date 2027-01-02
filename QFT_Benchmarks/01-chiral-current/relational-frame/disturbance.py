"""Check the pointer overlap entering each harmonic of the pulse energy."""
from itertools import product
import numpy as np


def test(w):
    x = np.arange(w)
    f = np.sqrt(2/(w+1))*np.sin(np.pi*(x+1)/(w+1))
    corr = np.correlate(f, f, 'full')

    def local(k):
        return corr[w-1+abs(k)] if abs(k) < w else 0

    def records(d, a, b, paired):
        t = max(0, -d-a), max(0, -d-b), max(0, 2*d-5)
        return tuple((v+1)//2 for v in t[:2]) + ((t[2]+1)//2,) if paired else (
            t[0], t[1], (t[2]+1)//2, (t[2]+1)//2)

    count = 0
    for a, b, k in product(range(4), range(4), range(-8, 9)):
        for d in (-35, 35):
            s, t = records(d, a, b, False), records(d+k, a, b, False)
            value = np.prod([local(v-u) for u, v in zip(s, t)])
            assert abs(value-local(k)**2) < 1e-13
            keep = sum(records(d+j, a, b, True) == records(d+j+k, a, b, True)
                       for j in (0, 1))
            target = 2 if k == 0 else int(abs(k) == 1 and d < 0 and (a-b) % 2 == 0)
            assert keep == target
            count += 1
    return count


if __name__ == '__main__':
    print(sum(test(w) for w in (1, 2, 6, 7, 15)), 'two-prime pointer overlap tests passed')
