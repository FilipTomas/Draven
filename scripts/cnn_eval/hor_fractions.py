"""Per read of a --dump-cnn file: k-mers, solid k-mers (count >= trough),
and k-mers over the HOR count, for replaying HOR-flag definitions.

  python hor_fractions.py <cnn_dump.bin> <trough> <hor_count> <out.tsv>
"""
import sys

import numpy as np

from cnn_dump import read_dump

dump, trough, hor_count, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
it = read_dump(dump)
next(it)
with open(out, "w") as f:
    f.write("name\tkmers\tsolid\thigh\n")
    for r in it:
        c = r.count  # saturated at 65535, above any HOR count used here
        f.write(f"{r.name}\t{len(c)}\t{int((c >= trough).sum())}\t{int((c > hor_count).sum())}\n")
