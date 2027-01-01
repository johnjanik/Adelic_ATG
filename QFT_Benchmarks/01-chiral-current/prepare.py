"""Generate the calibrated vacuum and pulse data. Do not import the scoring density."""
import hashlib
from pathlib import Path
import numpy as np
from pulses import spectrum
from receiver import Settings, correlations, labels


def main():
    digest = hashlib.sha256(Path("pulses.py").read_bytes()).hexdigest()
    if digest not in Path("PROTOCOL.md").read_text():
        raise ValueError("Holdout differs from the protocol")
    p = Settings()
    k, w = labels(p.shells, p.bins)
    a = p.cuts()
    c, m = correlations(k, w, spectrum, a, p.probes, p.decay)
    np.savez_compressed("records.npz", cuts=a, vacuum=c, means=m, noise=p.noise)
    print(f"{len(k)} rational labels, {m.shape[0]} probes, {m.shape[1]} cuts")


if __name__ == "__main__":
    main()
