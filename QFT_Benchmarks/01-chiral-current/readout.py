"""Make the blind prediction from records.npz only. The source file is dispensable."""
import csv
import numpy as np
from receiver import curvature, relative_entropy


def main():
    with np.load("records.npz", allow_pickle=False) as z:
        a = z["cuts"]
        d = relative_entropy(z["vacuum"], z["means"], float(z["noise"]))
    e = curvature(a, d)
    with open("prediction.csv", "w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["cut", "entropy_nats", "predicted_density"])
        for j in range(len(a)):
            writer.writerow([f"{a[j]:.16g}", f"{d[j]:.14g}",
                             f"{e[j-1]:.12g}" if 0 < j < len(a)-1 else ""])
    print(f"{len(d)} relative entropies and {len(e)} interior predictions")


if __name__ == "__main__":
    main()
