"""Does the target set still cover what the reads cover? Per haplotype, the
truth-placed bases covered by any read but by no target (draven corrects
targets only, so those bases are lost from the corrected output).

  python coverage_eval.py --truth TSV <prefix> [<prefix> ...]

A read placed with hap A (unknown/homozygous) covers both haplotypes; M or P
covers its own. Truth TSV columns: name, system, start, end, hap.
"""
import argparse

import numpy as np
import pandas as pd


def union(s, e):
    """Merged intervals of [s, e)."""
    if len(s) == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    o = np.argsort(s, kind="stable")
    s, e = s[o], e[o]
    run_end = np.maximum.accumulate(e)
    new = np.r_[True, s[1:] > run_end[:-1]]
    idx = np.flatnonzero(new)
    return s[idx], np.r_[run_end[idx[1:] - 1], run_end[-1]]


def length(s, e):
    return int((e - s).sum())


def minus(a, b):
    """Bases in union a not in union b (both merged, sorted)."""
    sa, ea = a
    sb, eb = b
    if len(sb) == 0:
        return length(sa, ea), sa, ea
    # covered part of each a-interval: sum of overlaps with b
    lost = 0
    out_s, out_e = [], []
    j0 = np.searchsorted(eb, sa, side="right")
    for i in range(len(sa)):
        j = j0[i]
        cur = sa[i]
        while j < len(sb) and sb[j] < ea[i]:
            if sb[j] > cur:
                out_s.append(cur); out_e.append(sb[j])
            cur = max(cur, eb[j])
            j += 1
        if cur < ea[i]:
            out_s.append(cur); out_e.append(ea[i])
    out_s, out_e = np.array(out_s, np.int64), np.array(out_e, np.int64)
    return length(out_s, out_e), out_s, out_e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("prefixes", nargs="+")
    args = ap.parse_args()
    truth = pd.read_csv(args.truth, sep="\t", names=["name", "system", "start", "end", "hap"])
    print(f"{'run':40s} {'hap':3s} {'read-covered Mb':>15s} {'target-covered Mb':>17s} "
          f"{'lost Mb':>8s} {'lost %':>7s} {'gaps >= 5 kb':>12s} {'gaps >= 20 kb':>13s}")
    for prefix in args.prefixes:
        r = pd.read_csv(prefix + ".reads.tsv", sep="\t", usecols=["name", "status"])
        t = r.merge(truth, on="name")
        for hap in "MP":
            h = t[(t.hap == hap) | (t.hap == "A")]
            read_cov = target_cov = lost = 0
            gaps = []
            for system, g in h.groupby("system"):
                s, e = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
                tg = (g.status == "target").to_numpy()
                a = union(s, e)
                b = union(s[tg], e[tg])
                read_cov += length(*a)
                target_cov += length(*b)
                l, gs, ge = minus(a, b)
                lost += l
                gaps.append(ge - gs)
            gaps = np.concatenate(gaps)
            print(f"{prefix.rstrip('/').split('/')[-2]:40s} {hap:3s} {read_cov / 1e6:15.2f} "
                  f"{target_cov / 1e6:17.2f} {lost / 1e6:8.3f} {100 * lost / read_cov:7.3f} "
                  f"{(gaps >= 5000).sum():12d} {(gaps >= 20000).sum():13d}")


if __name__ == "__main__":
    main()
