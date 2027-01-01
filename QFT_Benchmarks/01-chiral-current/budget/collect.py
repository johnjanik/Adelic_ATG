"""Simulate independent trials from the specified finite quantum preparation."""
from pathlib import Path
import hashlib
import numpy as np
from experiment import K, run
from holdout import spectrum


if __name__ == '__main__':
    digest = hashlib.sha256(Path("holdout.py").read_bytes()).hexdigest()
    if digest not in Path("PROTOCOL.md").read_text():
        raise ValueError("Unexpected pulse file")
    counts,slack = run(spectrum(K))
    np.savez_compressed("counts.npz",counts=counts.astype(np.int32))
    np.savez_compressed("supply.npz",slack=slack)
    print("count shape",counts.shape,"minimum unused successes",slack.min(axis=(0,1)))
