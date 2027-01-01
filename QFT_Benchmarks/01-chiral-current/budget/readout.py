"""The primary decoder needs only counts, calibration conventions and the original receiver."""
import numpy as np
from experiment import CUTS, SHOTS, calibration, decode


def reconstruct(counts, shots, cal, mean_bits=30, discard_phase=False):
    cubes = np.full(counts.shape[:2]+(len(CUTS)-2,), np.nan)
    for i,j in np.ndindex(counts.shape[:2]):
        x = counts[i,j]
        if (x < 0).any():  # cap reached, no prediction
            continue
        contrasts = x.astype(float)*2/shots - 1
        if discard_phase:
            contrasts[:,1] = 0
        cubes[i,j] = decode(contrasts,cal,mean_bits=mean_bits)
    return cubes


if __name__ == '__main__':
    with np.load('counts.npz',allow_pickle=False) as f:
        estimates = reconstruct(f['counts'],SHOTS,calibration())
    np.savez_compressed("predictions.npz",density=estimates,cuts=CUTS[1:-1])
    print("prediction shape",estimates.shape)
