"""How right draven's containment is, from --dump-candidates output and read
truth positions.

  python containment_eval.py <prefix> (--sim-names FAI | --truth TSV) [--slack 500]

<prefix>.reads.tsv / <prefix>.candidates.tsv come from --dump-candidates.
Truth per read: haplotype (M, P, or A = unknown/homozygous, compatible with
both), a coordinate system (e.g. chromosome) and an interval in it:
  --sim-names: badread names "<id>;chr18_MATERNAL;+strand;<start>-<end>;..."
               (-strand intervals are on the reverse complement: mirrored)
  --truth TSV: columns name, system, start, end, hap

A read is truly contained in another if both are on the same system, their
haplotypes are compatible, and the other's interval covers it within --slack.
"""
import argparse
import re

import numpy as np
import pandas as pd

VOTE_THRESHOLD = 3  # containment_threshold_


def truth_from_sim_names(names, contig_len):
    """badread gives a -strand read's interval on the reverse-complemented
    contig: mirror it (checked on reads against the reference)."""
    rows = []
    for n in names:
        m = re.match(r"[^;]*;([^;]+)_(MATERNAL|PATERNAL);([+-])strand;(\d+)-(\d+)", n)
        if m is None:
            rows.append((n, None, -1, -1, "A"))
            continue
        # coordinates are per haplotype contig: the system is the contig
        contig = f"{m.group(1)}_{m.group(2)}"
        start, end = int(m.group(4)), int(m.group(5))
        if m.group(3) == "-":
            start, end = contig_len[contig] - end, contig_len[contig] - start
        rows.append((n, contig, start, end, m.group(2)[0]))
    return pd.DataFrame(rows, columns=["name", "system", "start", "end", "hap"])


def count_containers(df, slack):
    """Per read, how many compatible reads truly contain it."""
    out = np.zeros(len(df), np.int64)
    for system, g in df[df.system.notna()].groupby("system"):
        idx = g.index.to_numpy()
        s = g.start.to_numpy(); e = g.end.to_numpy(); h = g.hap.to_numpy()
        order = np.argsort(s, kind="stable")
        s, e, h, idx = s[order], e[order], h[order], idx[order]
        longest = int((e - s).max()) + slack
        for i in range(len(s)):
            # a container starts at most slack after it, and at most the
            # longest read's length before it
            lo = np.searchsorted(s, s[i] - longest, side="left")
            hi = np.searchsorted(s, s[i] + slack, side="right")
            cs, ce, ch = s[lo:hi], e[lo:hi], h[lo:hi]
            ok = (ce >= e[i] - slack) & ((ch == h[i]) | (ch == "A") | (h[i] == "A"))
            out[idx[i]] = ok.sum() - 1  # itself
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--sim-names", metavar="FAI",
                    help="truth from badread names; FAI of the simulated contigs")
    ap.add_argument("--truth")
    ap.add_argument("--slack", type=int, default=500)
    args = ap.parse_args()

    reads = pd.read_csv(args.prefix + ".reads.tsv", sep="\t")
    if args.sim_names:
        contig_len = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(args.sim_names)}
        truth = truth_from_sim_names(reads.name, contig_len)
    else:
        truth = pd.read_csv(args.truth, sep="\t", names=["name", "system", "start", "end", "hap"])
    t = reads[["id", "name", "length", "status"]].merge(truth, on="name", how="left")
    t = t.sort_values("id").reset_index(drop=True)
    t["hap"] = t.hap.fillna("A")
    assert (t.id.to_numpy() == np.arange(len(t))).all()

    print("== read status")
    st = t.groupby("status").agg(reads=("id", "size"), gb=("length", lambda x: x.sum() / 1e9))
    st["share"] = st.reads / len(t)
    print(st.to_string())

    print(f"\n== truth (slack {args.slack} bp): reads with true containers")
    t["containers"] = count_containers(t, args.slack)
    known = t.system.notna()
    for k in (1, 2, 3):
        sel = known & (t.containers >= k)
        print(f"  >= {k} containers: {sel.sum()} reads ({sel.sum() / known.sum():.3f} of "
              f"{known.sum()} placed), {t.length[sel].sum() / 1e9:.3f} Gb")
    ct = pd.crosstab(t.status[known], np.minimum(t.containers[known], 3),
                     margins=True).rename(columns={3: ">=3"})
    print("status x true containers (capped at 3):")
    print(ct.to_string())

    cols = pd.read_csv(args.prefix + ".candidates.tsv", sep="\t", nrows=0).columns
    cand = pd.read_csv(args.prefix + ".candidates.tsv", sep="\t",
                       usecols=["lhs", "rhs", "label", "type"]
                               + (["nohap_vote"] if "nohap_vote" in cols else []))
    if "nohap_vote" not in cand:
        cand["nohap_vote"] = 0
    lhs64, rhs64 = cand.lhs.to_numpy(np.int64), cand.rhs.to_numpy(np.int64)
    pairs = np.unique(lhs64 * len(t) + rhs64)
    both = np.isin(pairs % len(t) * len(t) + pairs // len(t), pairs, assume_unique=True).sum()
    print(f"\n== candidates: {len(cand)} lines, {both} of {len(pairs)} pairs also stored reversed")
    print(pd.crosstab(cand.label, cand.type, margins=True).to_string())

    # containment votes: label 1 (or --nohap-containment), type 1 (lhs
    # contained) or 2 (rhs contained)
    v = cand[((cand.label == 1) | (cand.nohap_vote == 1)) & cand.type.isin([1, 2])]
    contained = np.where(v.type == 1, v.lhs, v.rhs)
    container = np.where(v.type == 1, v.rhs, v.lhs)
    a, b = t.iloc[contained], t.iloc[container]
    same_sys = (a.system.to_numpy() == b.system.to_numpy()) & a.system.notna().to_numpy()
    ha, hb = a.hap.to_numpy(), b.hap.to_numpy()
    compat = (ha == hb) | (ha == "A") | (hb == "A")
    a_s, a_e = a.start.to_numpy(), a.end.to_numpy()
    b_s, b_e = b.start.to_numpy(), b.end.to_numpy()
    overlap = same_sys & (np.minimum(a_e, b_e) > np.maximum(a_s, b_s))
    covers = same_sys & (b_s <= a_s + args.slack) & (b_e >= a_e - args.slack)
    known_pair = a.system.notna().to_numpy() & b.system.notna().to_numpy()
    cat = np.where(~known_pair, "read not placed",
          np.where(~compat, "other haplotype",
          np.where(covers, "true containment",
          np.where(overlap, "same-hap overlap, not containment",
                   "same hap, no true overlap"))))
    print(f"\n== strong containment candidates (label 1 or nohap_vote, type 1/2): {len(v)}"
          f" ({(v.nohap_vote == 1).sum()} by nohap_vote)")
    print(pd.Series(cat).value_counts().to_string())

    # contained reads: is any of their votes a true same-hap containment?
    vote_ok = pd.DataFrame({"read": contained, "ok": (covers & compat)})
    per_read = vote_ok.groupby("read").ok.agg(["sum", "size"])
    c_ids = t.index[t.status == "contained"]
    pr = per_read.reindex(c_ids, fill_value=0)
    print(f"\n== contained reads: {len(c_ids)}")
    print(f"  with >= 1 true same-hap containment vote: {(pr['sum'] > 0).sum()}")
    print(f"  with no true one (wrongly contained): {(pr['sum'] == 0).sum()}")
    if (pr['sum'] == 0).any():
        bad = vote_ok[vote_ok.read.isin(pr.index[pr['sum'] == 0])]
        bad_cat = pd.Series(cat[vote_ok.read.isin(pr.index[pr['sum'] == 0]).to_numpy()])
        print("  their votes: " + ", ".join(f"{k} {v}" for k, v in bad_cat.value_counts().items()))

    # truly containable (>= 2 containers) but corrected: why
    missed = t.index[known & (t.containers >= 2) & (t.status == "target")]
    any_pair = cand[cand.lhs.isin(missed) | cand.rhs.isin(missed)]
    print(f"\n== truly containable (>= 2 containers) but still a target: {len(missed)}")
    if len(missed):
        # the candidate overlaps with a true container, by label
        mm = any_pair.copy()
        mm["read"] = np.where(mm.lhs.isin(missed), mm.lhs, mm.rhs)
        mm["other"] = np.where(mm.lhs.isin(missed), mm.rhs, mm.lhs)
        r_, o_ = t.iloc[mm.read], t.iloc[mm.other]
        cov = ((r_.system.to_numpy() == o_.system.to_numpy())
               & ((r_.hap.to_numpy() == o_.hap.to_numpy()) | (r_.hap.to_numpy() == "A") | (o_.hap.to_numpy() == "A"))
               & (o_.start.to_numpy() <= r_.start.to_numpy() + args.slack)
               & (o_.end.to_numpy() >= r_.end.to_numpy() - args.slack))
        mm = mm[cov]
        found = mm.groupby("read").label.agg(lambda x: tuple(sorted(set(x))))
        n_found = found.reindex(missed).notna().sum()
        print(f"  with a candidate overlap to a true container: {n_found}; without: {len(missed) - n_found}")
        lab = mm.groupby("read").label.max().reindex(missed).dropna()
        print("  their best label with a true container (1 strong, 2 HOR/backbone, 0 weak): "
              + ", ".join(f"{int(k)}: {v}" for k, v in lab.value_counts().sort_index().items()))


if __name__ == "__main__":
    main()
