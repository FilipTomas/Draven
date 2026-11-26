"""Real-data read truth for containment_eval.py --truth: haplotype from the
read's k-mers (kmer_truth), position from a mapping to one haplotype.

  python real_truth.py fasta <cnn_dump.bin> <out.fa>      # reads of a dump
  python real_truth.py table <reads.truth> <mat.paf> <out.tsv>

Haplotype: M if maternal-only k-mers (copies in M, none in P) are >= 3x the
paternal-only ones and >= 20, P likewise, else A (homozygous or unclear;
compatible with both). Position: the longest primary alignment, kept only
if it covers >= 90% of the read; the system is its contig.
"""
import sys

import numpy as np


def fasta(dump, out):
    from cnn_dump import read_dump
    it = read_dump(dump)
    next(it)
    with open(out, "w") as f:
        for r in it:
            f.write(f">{r.name}\n{bytes(r.seq).decode()}\n")


def table(truth_path, paf, out):
    from cnn_eval import read_truth
    hap = {}
    for name, t in read_truth(truth_path):
        mat, pat = t >> 4, t & 15
        m = int(((mat > 0) & (pat == 0)).sum())
        p = int(((pat > 0) & (mat == 0)).sum())
        hap[name] = "M" if m >= 20 and m >= 3 * p else "P" if p >= 20 and p >= 3 * m else "A"
    best = {}
    with open(paf) as f:
        for line in f:
            c = line.split("\t")
            if "tp:A:P" not in line:
                continue
            qlen, qs, qe = int(c[1]), int(c[2]), int(c[3])
            if c[0] not in best or qe - qs > best[c[0]][0]:
                best[c[0]] = (qe - qs, qlen, c[5], int(c[7]), int(c[8]))
    n = placed = 0
    with open(out, "w") as f:
        for name, h in hap.items():
            n += 1
            b = best.get(name)
            if b is None or b[0] < 0.9 * b[1]:
                continue
            placed += 1
            f.write(f"{name}\t{b[2]}\t{b[3]}\t{b[4]}\t{h}\n")
    counts = {k: sum(v == k for v in hap.values()) for k in "MPA"}
    print(f"{n} reads, {placed} placed (>= 90% aligned); haplotype {counts}")


if __name__ == "__main__":
    {"fasta": fasta, "table": table}[sys.argv[1]](*sys.argv[2:])
