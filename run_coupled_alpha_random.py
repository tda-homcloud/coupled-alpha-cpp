import sys
import subprocess as sp

import numpy as np


def main(dim, m, n):
    rng = np.random.default_rng(seed=84912)
    xs = rng.uniform(0, 1, (m, dim))
    ys = rng.uniform(0, 1, (n, dim))

    with open("labels_pc.txt", "w") as f:
        for k in range(xs.shape[0]):
            print("0 {}".format(" ".join(map(str, xs[k, :]))), file=f)

        for k in range(ys.shape[0]):
            print("1 {}".format(" ".join(map(str, ys[k, :]))), file=f)

    result = sp.run(["./coupled_alpha", str(dim), "labels_pc.txt"], capture_output=True, text=True, check=True)
    print(result.stderr)
    
if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
