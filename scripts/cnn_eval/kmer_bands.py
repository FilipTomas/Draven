"""Per read of a --dump-cnn file: how many of its k-mers fall in each count
band (genome-wide counts), e.g. to find reads from segmental duplications
(k-mers at 2-10x the diploid peak) or satellites. Reads the dump
sequentially in large blocks (mmap over the network share is ~8 MB/s).

  python kmer_bands.py <cnn_dump.bin> <out.tsv> [--edges 11 30 60 100 200 400 1000 10000 44850]

Output columns: name, kmers, then one column per band [edge_i, edge_i+1),
named c<lo>_<hi> (the first band starts at 0, the last is open-ended).
"""
import argparse
import struct
import sys
import time

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("out")
    ap.add_argument("--edges", type=int, nargs="+",
                    default=[11, 30, 60, 100, 200, 400, 1000, 10000, 44850])
    args = ap.parse_args()
    edges = np.array(args.edges)
    lo = [0] + args.edges
    hi = args.edges + ["inf"]
    names = [f"c{a}_{b}" for a, b in zip(lo, hi)]

    u32 = struct.Struct("<I")
    with open(args.dump, "rb", buffering=64 << 20) as f, open(args.out, "w") as o:
        if f.read(6) != b"DCNNv1":
            sys.exit(f"{args.dump}: not a --dump-cnn file")
        f.read(18)  # rest of the 24-byte header
        o.write("name\tkmers\t" + "\t".join(names) + "\n")
        n = 0
        t0 = time.time()
        while True:
            b = f.read(4)
            if len(b) < 4:
                break
            name = f.read(u32.unpack(b)[0]).decode()
            read_len = u32.unpack(f.read(4))[0]
            f.seek(read_len, 1)
            n_pos = u32.unpack(f.read(4))[0]
            count = np.frombuffer(f.read(2 * n_pos), dtype="<u2")
            f.seek(2 * n_pos, 1)  # avg_q, min_q
            n_win = u32.unpack(f.read(4))[0]
            f.seek(n_win + 1, 1)  # classes, is_hor
            bands = np.bincount(np.searchsorted(edges, count, side="right"), minlength=len(names))
            o.write(f"{name}\t{n_pos}\t" + "\t".join(map(str, bands)) + "\n")
            n += 1
            if n % 50000 == 0:
                gb = f.tell() / 1e9
                print(f"{n} reads, {gb:.1f} GB, {gb * 1e3 / (time.time() - t0):.0f} MB/s", flush=True)
        print(f"done: {n} reads", flush=True)


if __name__ == "__main__":
    main()
