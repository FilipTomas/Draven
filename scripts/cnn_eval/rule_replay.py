"""Replay draven's overlap labels and containment from a --dump-candidates
dump, under the current rule or a changed one, without rerunning draven.

  python rule_replay.py <prefix> [--truth TSV | --sim-names FAI] [--slack 500]

Label rule (graph_constructor.cpp, mapping features):
  both reads HOR, or no haploid signal (lhs_hap or rhs_hap <= 0.0005):
      2 if diploid Jaccard > 0.33 (both HOR) / 0.66 (else), otherwise 0
  else: 1 if haploid Jaccard > 0.05, 2 if > 0.025, otherwise 0
Containment: each label-1 containment candidate gives its contained read 2
votes (stored for both reads); >= 3 votes = contained. Backbone: reads of a
label-2 or label-1 dovetail candidate, or with 1-2 votes. Target = backbone
and not contained; weak_only = has candidates, neither.

With truth, each rule's newly contained reads are checked (as in
containment_eval.py): contained with a true same-hap container or not.
"""
import argparse

import numpy as np
import pandas as pd

from containment_eval import count_containers, truth_from_sim_names


def labels(c, ignore_hor=False, strong=0.05, weak=0.025, hor_flag=None):
    """hor_flag: per read, flagged HOR (replaces the dumped flags)."""
    hap = (c.lhs_hap.to_numpy() > 0.0005) & (c.rhs_hap.to_numpy() > 0.0005)
    both_hor = (c.q_hor.to_numpy() == 1) & (c.t_hor.to_numpy() == 1)
    if hor_flag is not None:
        both_hor = hor_flag[c.lhs.to_numpy()] & hor_flag[c.rhs.to_numpy()]
    if ignore_hor:
        both_hor = np.zeros_like(both_hor)
    jac, dip = c.jaccard.to_numpy(), c.dip_jaccard.to_numpy()
    lab = np.where(jac > strong, 1, np.where(jac > weak, 2, 0))
    lab = np.where(both_hor, np.where(dip > 0.33, 2, 0),
          np.where(~hap, np.where(dip > 0.66, 2, 0), lab))
    return lab.astype(np.int8)


def statuses(c, lab, n_reads, vote=None):
    """vote: candidates that vote as strong whatever their label
    (--nohap-containment; the dump's nohap_vote column)."""
    typ, lhs, rhs = c.type.to_numpy(), c.lhs.to_numpy(), c.rhs.to_numpy()
    strong = lab == 1
    if vote is not None:
        strong = strong | vote
    strong_cont = strong & ((typ == 1) | (typ == 2))
    contained_read = np.where(typ == 1, lhs, rhs)[strong_cont]
    votes = 2 * np.bincount(contained_read, minlength=n_reads)
    bb_pair = (~strong & (lab == 2)) | (strong & ((typ == 3) | (typ == 4)))
    backbone = np.zeros(n_reads, bool)
    backbone[lhs[bb_pair]] = True
    backbone[rhs[bb_pair]] = True
    backbone |= (votes > 0) & (votes < 3)
    has = np.zeros(n_reads, bool)
    has[lhs] = True
    has[rhs] = True
    contained = votes >= 3
    return np.where(contained, "contained", np.where(backbone, "target",
                    np.where(has, "weak_only", "no_candidates"))), strong_cont


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--truth")
    ap.add_argument("--sim-names", metavar="FAI")
    ap.add_argument("--slack", type=int, default=500)
    args = ap.parse_args()

    reads = pd.read_csv(args.prefix + ".reads.tsv", sep="\t")
    n = len(reads)
    cols = pd.read_csv(args.prefix + ".candidates.tsv", sep="\t", nrows=0).columns
    c = pd.read_csv(args.prefix + ".candidates.tsv", sep="\t",
                    usecols=["lhs", "rhs", "label", "type", "q_hor", "t_hor",
                             "lhs_hap", "rhs_hap", "jaccard", "dip_jaccard"]
                            + (["nohap_vote"] if "nohap_vote" in cols else []),
                    dtype={"lhs": np.int32, "rhs": np.int32, "label": np.int8,
                           "type": np.int8, "q_hor": np.int8, "t_hor": np.int8})
    # --nohap-containment votes as dumped; the rules below keep them
    vote = c.nohap_vote.to_numpy() == 1 if "nohap_vote" in c else None
    if vote is not None:
        print(f"{vote.sum()} candidates vote for containment without haploid signal")
    base = labels(c)
    print(f"{n} reads, {len(c)} candidates; current rule reproduces "
          f"{(base == c.label.to_numpy()).mean():.6f} of dumped labels")
    st, _ = statuses(c, c.label.to_numpy(), n, vote)
    print(f"replayed statuses equal draven's for {(st == reads.status.to_numpy()).mean():.6f} of reads")

    truth = None
    if args.truth or args.sim_names:
        if args.sim_names:
            contig_len = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(args.sim_names)}
            truth = truth_from_sim_names(reads.name, contig_len)
        else:
            truth = pd.read_csv(args.truth, sep="\t", names=["name", "system", "start", "end", "hap"])
        t = reads[["id", "name"]].merge(truth, on="name", how="left").sort_values("id")
        t["hap"] = t.hap.fillna("A")
        t = t.reset_index(drop=True)
        t["containers"] = count_containers(t, args.slack)
        placed = t.system.notna().to_numpy()
        sys_, s_, e_, h_ = t.system.to_numpy(), t.start.to_numpy(), t.end.to_numpy(), t.hap.to_numpy()
        print(f"truth: {placed.sum()} of {n} reads placed; "
              f"{(placed & (t.containers >= 2)).sum()} have >= 2 true containers")

    hp = reads.hor_percent.to_numpy()
    rules = [("current (HOR: >= 5% of k-mers over 1150x peak)", dict())]
    rules += [(f"HOR: >= {x}% of k-mers", dict(hor_flag=hp >= x)) for x in (20, 30, 40, 50)]
    rules += [("ignore HOR flag", dict(ignore_hor=True))]
    lengths = reads.length.to_numpy()
    print(f"\n{'rule':48s} {'targets':>9s} {'Gb':>7s} {'contained':>10s} {'weak_only':>10s}"
          + ("  wrongly_contained  containable_targets" if truth is not None else ""))
    for name, kw in rules:
        lab = labels(c, **kw)
        st, strong_cont = statuses(c, lab, n, vote)
        line = (f"{name:48s} {(st == 'target').sum():9d} {lengths[st == 'target'].sum() / 1e9:7.2f} "
                f"{(st == 'contained').sum():10d} {(st == 'weak_only').sum():10d}")
        if truth is not None:
            # a contained read is right if one of its votes is a true
            # same-hap containment
            typ, lhs, rhs = c.type.to_numpy(), c.lhs.to_numpy(), c.rhs.to_numpy()
            a = np.where(typ == 1, lhs, rhs)[strong_cont]
            b = np.where(typ == 1, rhs, lhs)[strong_cont]
            ok = (placed[a] & placed[b] & (sys_[a] == sys_[b])
                  & ((h_[a] == h_[b]) | (h_[a] == "A") | (h_[b] == "A"))
                  & (s_[b] <= s_[a] + args.slack) & (e_[b] >= e_[a] - args.slack))
            good = np.zeros(n, bool)
            good[a[ok]] = True
            cont = st == "contained"
            wrong = (cont & placed & ~good).sum()
            containable = ((st == "target") & placed & (t.containers.to_numpy() >= 2)).sum()
            line += f"  {wrong:17d}  {containable:19d}"
        print(line)


if __name__ == "__main__":
    main()
