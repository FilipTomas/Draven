"""Window classes for draven --cnn-classes from kmer_truth labels (an oracle
run): per read, its windows of 10 k-mers labelled as the CNN's training
data was (E if any k-mer is E, else H if >= 60% are H, else D).

  python make_classes.py <cnn_dump.bin> <reads.truth> <out.wcls>

Window counts come from the dump (draven checks them; reads without classes
or with another count run the CNN).
"""
import struct
import sys

import numpy as np

from cnn_dump import read_dump
from cnn_eval import read_truth, truth_classes
from cnn_sweep import window_truth


def main():
    dump, truth_path, out = sys.argv[1:4]
    truth = dict(read_truth(truth_path))
    it = read_dump(dump)
    next(it)
    n = written = 0
    counts = np.zeros(3, np.int64)
    with open(out, "wb") as f:
        f.write(b"WCLSv1\0\0")
        for rec in it:
            n += 1
            t = truth.get(rec.name)
            if t is None or len(rec.cls) == 0:
                continue
            tc, _ = truth_classes(t)
            wt = window_truth(tc, len(rec.cls)).astype(np.uint8)
            name = rec.name.encode()
            f.write(struct.pack("<I", len(name)) + name + struct.pack("<I", len(wt)))
            f.write(wt.tobytes())
            counts += np.bincount(wt, minlength=3)
            written += 1
    share = counts / max(counts.sum(), 1)
    print(f"{written} of {n} reads written to {out}; windows D {share[0]:.4f} "
          f"H {share[1]:.4f} E {share[2]:.4f}")


if __name__ == "__main__":
    main()
