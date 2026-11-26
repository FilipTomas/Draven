"""Corrected-read accuracy on the 60k sampled targets: v4 and minimap2 (from
targets_60k_baseline.tsv) against new BamConcordance CSVs (e.g. top 60 /
top 30 overlaps per window), with the shared_read_comparison definitions:

  errors = mismatch + nonHp ins + nonHp del + hp ins + hp del (bp)
  per 10 kb of sum(hcReadLengthBp), primary records only; parent id = read
  name without one trailing ":<n>" (HERRO splits a read into fragments)
  similar span: evaluated bases within 0.9x of minimap2's for that parent

  python compare_topk.py <targets_60k_baseline.tsv> NAME=all_concordance.csv ...
"""
import re
import sys

import pandas as pd

ERR = ["mismatchBp", "nonHpInsertionBp", "nonHpDeletionBp", "hpInsertionBp", "hpDeletionBp"]


def per_parent(csv, parents):
    d = pd.read_csv(csv, usecols=["#read", "alignmentType", "hcReadLengthBp"] + ERR)
    d = d[d.alignmentType == "Primary"]
    d["parent"] = d["#read"].str.replace(r":[0-9]+$", "", regex=True)
    d = d[d.parent.isin(parents)]
    d["errors"] = d[ERR].sum(axis=1)
    return d.groupby("parent").agg(fragments=("errors", "size"),
                                   bases=("hcReadLengthBp", "sum"), errors=("errors", "sum"))


def main():
    base = pd.read_csv(sys.argv[1], sep="\t").set_index("parent_id")
    parents = set(base.index)
    runs = {
        "v4": base.rename(columns={"draven_fragments": "fragments", "draven_evaluated_bases": "bases",
                                   "draven_errors": "errors"})[["fragments", "bases", "errors"]],
        "minimap2": base.rename(columns={"mm2_fragments": "fragments", "mm2_evaluated_bases": "bases",
                                         "mm2_errors": "errors"})[["fragments", "bases", "errors"]],
    }
    for arg in sys.argv[2:]:
        name, csv = arg.split("=", 1)
        runs[name] = per_parent(csv, parents)
    mm2_bases = runs["minimap2"].bases
    everywhere = set.intersection(*(set(r.index[r.bases > 0]) for r in runs.values()))
    similar = {p for p in everywhere
               if all(abs(r.bases[p] / mm2_bases[p] - 1) <= 0.1 for r in runs.values())}
    print(f"{len(parents)} sampled targets; corrected by all {len(runs)}: {len(everywhere)}; "
          f"similar span (within 10% of minimap2) in all: {len(similar)}")
    print(f"\n{'run':12s} {'parents':>8s} {'Gb':>7s} {'err/10kb':>9s} {'Q':>6s}   "
          f"{'shared err/10kb':>15s} {'similar-span err/10kb':>22s}")
    import math
    for name, r in runs.items():
        r = r[r.bases > 0]
        def rate(sub):
            b, e = sub.bases.sum(), sub.errors.sum()
            return 1e4 * e / b if b else float("nan")
        own = rate(r)
        q = -10 * math.log10(own / 1e4) if own > 0 else float("inf")
        print(f"{name:12s} {len(r):8d} {r.bases.sum() / 1e9:7.3f} {own:9.3f} {q:6.2f}   "
              f"{rate(r.loc[sorted(everywhere)]):15.3f} {rate(r.loc[sorted(similar)]):22.3f}")

    # each run against minimap2, read by read (reads both corrected)
    mm2 = runs["minimap2"]
    for name, r in runs.items():
        if name == "minimap2":
            continue
        both = sorted(set(r.index[r.bases > 0]) & set(mm2.index[mm2.bases > 0]))
        sim = [p for p in both if abs(r.bases[p] / mm2.bases[p] - 1) <= 0.1]
        a = 1e4 * r.errors[both] / r.bases[both]
        b = 1e4 * mm2.errors[both] / mm2.bases[both]
        rate = lambda x, s: 1e4 * x.errors[s].sum() / x.bases[s].sum()
        print(f"\n{name} vs minimap2, {len(both)} reads corrected by both "
              f"({len(sim)} with spans within 10%):")
        print(f"  errors/10kb: {name} {rate(r, both):.3f} vs minimap2 {rate(mm2, both):.3f}; "
              f"similar span: {rate(r, sim):.3f} vs {rate(mm2, sim):.3f}")
        print(f"  reads where {name} has fewer errors/10kb: {(a < b).mean():.3f}, equal: "
              f"{(a == b).mean():.3f}, more: {(a > b).mean():.3f}; corrected bases "
              f"{r.bases[both].sum() / mm2.bases[both].sum():.3f}x minimap2's")


if __name__ == "__main__":
    main()
