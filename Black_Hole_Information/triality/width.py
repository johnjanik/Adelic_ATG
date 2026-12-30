"""Spectral-width certificate for hidden records of a word-preserving attempt."""
import numpy as np
from statistic import matrices
from frame import write


def width(vals):
    return np.log(vals[-1])-np.log(vals[0])


def main():
    rng = np.random.default_rng(421)
    rows = []
    for r in (1, 2, 3):
        _, D, _, Z, _ = matrices(r)
        D, Z = [np.array(a, dtype=int) for a in (D, Z)]
        n = len(D)
        z = Z.diagonal()
        signs = np.outer(z, z)
        for x in (1.e-5, .01, .1, .2, .6):
            R = x**D/n
            val = np.linalg.eigvalsh(R)
            gap = 1-val[-2]/val[-1]
            for name, p in [('clean', 1.), ('partial', .75), ('perfect', 0.), ('phase', -1.)]:
                G = (1+p)/2+(1-p)*signs/2
                out = np.linalg.eigvalsh(R*G)
                loss = width(val)-width(out)
                dx = (val[-1]-out[-1])/val[-1]
                assert dx <= loss+1.e-11
                assert 1-p*p <= 2*n*dx/gap+1.e-8
                if abs(p) == 1:
                    assert abs(loss) < 1.e-10
                else:
                    assert dx > 0
                rows.append([r, x, name, *[f'{t:.12g}' for t in
                             (width(val), width(out), loss, dx, 1-p*p, 2*n*dx/gap)]])
            for k in range(32):
                V = rng.standard_normal((n, 5))+1j*rng.standard_normal((n, 5))
                V = V/np.linalg.norm(V, axis=1)[:, None]
                G = V@V.conj().T
                out = np.linalg.eigvalsh(R*G)
                dt = 1-np.linalg.eigvalsh(G)[-1]/n
                dx = (val[-1]-out[-1])/val[-1]
                assert abs(1-abs(G)**2).max() <= 2*n*dt+1.e-12
                assert dt*gap <= dx+1.e-12 and dx <= width(val)-width(out)+1.e-12
    write('width', 'r x device input output width_loss top_fraction_loss hidden_td2 bound', rows)
    print(len(rows), 'spectral cases plus 480 complex Gram examples verified.')


if __name__ == '__main__':
    main()
