"""Genome-wide: does a target set still cover what the reads cover? Uses one
mapping of every raw read to the diploid reference (no truth haplotypes), so
it can compare target sets before HERRO is run.

  python genome_coverage.py --map best_alignment.tsv NAME=targets.txt [NAME=targets.txt ...]

--map: name, qlen, qstart, qend, strand, contig, tstart, tend, mapq (one row
per read, e.g. cnn_eval/truth_map/best_alignment.tsv). Contigs are named
chrN_MATERNAL / chrN_PATERNAL; chrM is ignored.
targets.txt: one target read name per line (e.g. column 6 of correction.paf).

Per haplotype (autosomes, chrX, chrY): bases covered by any read, by a target,
and lost (covered by reads but by no target), with the lost stretches >= 5 kb
and >= 20 kb. In homozygous regions a read lands on either haplotype at
random (mapq 0), so a read and the target covering it can sit on different
haplotypes and the loss is overstated. "unique" counts only bases covered by
reads with mapq >= --min-mapq (placed on their haplotype) against all
targets: the better estimate of real haplotype loss.
"""
import argparse
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from coverage_eval import length, minus, union  # noqa: E402


def group_of(contig):
    chrom, _, hap = contig.partition("_")
    if chrom in ("chrX", "chrY"):
        return f"{chrom} {hap[:3].lower()}"
    return f"autosomes {hap[:3].lower()}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--map", required=True)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--per-chrom", action="store_true", help="also print lost Mb per contig")
    ap.add_argument("runs", nargs="+", metavar="NAME=targets.txt")
    args = ap.parse_args()

    m = pd.read_csv(args.map, sep="\t", header=None, usecols=[0, 5, 6, 7, 8],
                    names=["name", "contig", "start", "end", "mapq"])
    m = m[m.contig.str.contains("_")]
    runs = []
    for r in args.runs:
        name, path = r.split("=", 1)
        t = pd.read_csv(path, header=None, names=["name"]).name
        runs.append((name, set(t)))
        placed = m.name.isin(runs[-1][1]).sum()
        print(f"{name}: {len(runs[-1][1])} targets, {placed} placed on the reference")
    print(f"{len(m)} reads placed; unique = mapq >= {args.min_mapq} "
          f"({(m.mapq >= args.min_mapq).mean():.3f} of placed reads)\n")

    rows = []
    per_chrom = []
    for contig, g in m.groupby("contig"):
        s, e = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
        uq = (g.mapq >= args.min_mapq).to_numpy()
        a, au = union(s, e), union(s[uq], e[uq])
        for name, targets in runs:
            tg = g.name.isin(targets).to_numpy()
            b = union(s[tg], e[tg])
            lost, gs, ge = minus(a, b)
            lost_u, us, ue = minus(au, b)
            rows.append(dict(run=name, group=group_of(contig), read=length(*a), target=length(*b),
                             lost=lost, gap5=int(((ge - gs) >= 5000).sum()),
                             gap20=int(((ge - gs) >= 20000).sum()), read_u=length(*au),
                             lost_u=lost_u, gap5_u=int(((ue - us) >= 5000).sum()),
                             gap20_u=int(((ue - us) >= 20000).sum())))
            per_chrom.append((contig, name, lost_u))
    d = pd.DataFrame(rows).groupby(["group", "run"], sort=False).sum().reset_index()
    order = {n: i for i, (n, _) in enumerate(runs)}
    d = d.sort_values(["group", "run"], key=lambda c: c.map(order) if c.name == "run" else c)

    print(f"{'haplotype':14s} {'run':12s} {'read Mb':>9s} {'target Mb':>9s} {'lost Mb':>8s} "
          f"{'lost %':>7s} {'>=5kb':>6s} {'>=20kb':>6s} | {'unique: read Mb':>15s} {'lost Mb':>8s} "
          f"{'lost %':>7s} {'>=5kb':>6s} {'>=20kb':>6s}")
    for _, r in d.iterrows():
        print(f"{r.group:14s} {r.run:12s} {r.read / 1e6:9.1f} {r.target / 1e6:9.1f} "
              f"{r.lost / 1e6:8.3f} {100 * r.lost / r.read:7.3f} {r.gap5:6d} {r.gap20:6d} | "
              f"{r.read_u / 1e6:15.1f} {r.lost_u / 1e6:8.3f} {100 * r.lost_u / r.read_u:7.3f} "
              f"{r.gap5_u:6d} {r.gap20_u:6d}")
    if args.per_chrom:
        pc = pd.DataFrame(per_chrom, columns=["contig", "run", "lost_u"]).pivot(
            index="contig", columns="run", values="lost_u")[[n for n, _ in runs]] / 1e6
        print("\nunique lost Mb per contig")
        print(pc.round(3).to_string())


if __name__ == "__main__":
    main()
