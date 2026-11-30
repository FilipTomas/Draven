"""Where does --nohap-containment lose haplotype coverage, which reads cause
it, and can a vote filter keep them as targets? From one --dump-candidates
dump of a --nohap-containment run (it has the nohap_vote column) and a truth
TSV (name, system, start, end, hap).

  python lost_coverage.py <prefix> --truth TSV [--systems chr5_ chr9_ ...]

Statuses are replayed (rule_replay.statuses, exact): "base" = no extra votes,
"nohap" = the dumped votes. Coverage per haplotype as in coverage_eval.py.
Newly lost = lost with nohap, not lost in base. A culprit is a read contained
only under nohap (target in base) on the lost haplotype (or A) overlapping a
newly lost stretch. Then: culprits vs the other nohap-contained reads by vote
features, and vote filters replayed with their targets, wrong containments
and lost coverage.
"""
import argparse

import numpy as np
import pandas as pd

from coverage_eval import length, minus, union
from rule_replay import statuses

HAP = 0.0005  # haploid-signal cut (graph_constructor.cpp)


def lost_intervals(t, status, systems):
    """{(hap, system): (starts, ends)} of bases covered by reads, not targets."""
    out = {}
    for hap in "MP":
        h = t[t.placed & t.system.isin(systems) & ((t.hap == hap) | (t.hap == "A"))]
        for system, g in h.groupby("system"):
            s, e = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
            tg = status[g.index.to_numpy()] == "target"
            _, gs, ge = minus(union(s, e), union(s[tg], e[tg]))
            out[(hap, system)] = (gs, ge)
    return out


def summary(t, status, systems, lengths):
    lo = lost_intervals(t, status, systems)
    r = {"targets": int((status == "target").sum()),
         "Gb": lengths[status == "target"].sum() / 1e9}
    for hap in "MP":
        iv = [v for k, v in lo.items() if k[0] == hap]
        r[f"lost {hap} Mb"] = sum(length(*v) for v in iv) / 1e6
        r[f"gaps>=20kb {hap}"] = int(sum(((e - s) >= 20000).sum() for s, e in iv))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--systems", nargs="*",
                    default=["chr5_MATERNAL", "chr9_MATERNAL", "chr18_MATERNAL", "chr22_MATERNAL"],
                    help="truth systems to score (others hold misplaced reads)")
    ap.add_argument("--slack", type=int, default=500)
    ap.add_argument("--bands", help="kmer_bands.py output for these reads: adds the multi-copy "
                    "fraction (solid k-mers with counts in [--mc-lo, --mc-hi)) and filters on it")
    ap.add_argument("--mc-lo", type=int, default=60)
    ap.add_argument("--mc-hi", type=int, default=400)
    args = ap.parse_args()

    reads = pd.read_csv(args.prefix + ".reads.tsv", sep="\t")
    n = len(reads)
    c = pd.read_csv(args.prefix + ".candidates.tsv", sep="\t",
                    usecols=["lhs", "rhs", "label", "type", "q_hor", "t_hor", "lhs_hap", "rhs_hap",
                             "jaccard", "dip_jaccard", "nohap_vote"],
                    dtype={"lhs": np.int32, "rhs": np.int32, "label": np.int8, "type": np.int8,
                           "q_hor": np.int8, "t_hor": np.int8, "nohap_vote": np.int8,
                           "lhs_hap": np.float32, "rhs_hap": np.float32,
                           "jaccard": np.float32, "dip_jaccard": np.float32})
    truth = pd.read_csv(args.truth, sep="\t", names=["name", "system", "start", "end", "hap"])
    t = reads[["id", "name", "length", "hor_percent"]].merge(truth, on="name", how="left")
    t = t.sort_values("id").reset_index(drop=True)
    t["hap"] = t.hap.fillna("A")
    t["placed"] = t.system.notna()
    lengths = t.length.to_numpy()
    mc = None
    if args.bands:
        bd = pd.read_csv(args.bands, sep="\t")
        cols = [x for x in bd.columns if x.startswith("c")]
        lo = np.array([int(x[1:].split("_")[0]) for x in cols])
        solid = bd[[x for x, l in zip(cols, lo) if l >= 11]].sum(axis=1)
        multi = bd[[x for x, l in zip(cols, lo) if args.mc_lo <= l < args.mc_hi]].sum(axis=1)
        bd["mc"] = multi / solid.clip(lower=1)
        mc = t[["name"]].merge(bd[["name", "mc"]], on="name", how="left").mc.fillna(0).to_numpy()
        print(f"multi-copy fraction (solid k-mers with counts in [{args.mc_lo}, {args.mc_hi})) for "
              f"{t.name.isin(bd.name).sum()} of {n} reads")

    lab = c.label.to_numpy()
    vote = c.nohap_vote.to_numpy() == 1
    st_base, _ = statuses(c, lab, n)
    st_nohap, _ = statuses(c, lab, n, vote)
    assert (st_nohap == reads.status.to_numpy()).all(), "replay differs from the dumped statuses"

    # --- where: newly lost stretches
    lo_b, lo_n = lost_intervals(t, st_base, args.systems), lost_intervals(t, st_nohap, args.systems)
    new = {}
    for k, (s, e) in lo_n.items():
        bs, be = lo_b.get(k, (np.zeros(0, np.int64), np.zeros(0, np.int64)))
        _, ns, ne = minus(union(s, e), union(bs, be))
        if len(ns):
            new[k] = (ns, ne)
    nl = pd.DataFrame([(k[0], k[1], s, e) for k, (ss, ee) in new.items() for s, e in zip(ss, ee)],
                      columns=["hap", "system", "start", "end"])
    nl["len"] = nl.end - nl.start
    print(f"== newly lost with nohap (vs base) on {', '.join(args.systems)}")
    print(f"  {len(nl)} stretches, {nl.len.sum() / 1e6:.3f} Mb; by hap: "
          + ", ".join(f"{h} {g.len.sum() / 1e6:.3f} Mb ({len(g)})" for h, g in nl.groupby("hap")))
    q = nl.len.quantile([0.5, 0.9, 0.99]).astype(int).tolist()
    print(f"  stretch length median {q[0]}, p90 {q[1]}, p99 {q[2]}, max {nl.len.max()}; "
          f">= 5 kb: {(nl.len >= 5000).sum()} ({nl.len[nl.len >= 5000].sum() / nl.len.sum():.2f} of bases)")
    print("  by system (Mb, 10-Mb bins with the most loss):")
    nl["bin"] = nl.start // 10_000_000 * 10
    top = nl.groupby(["system", "bin"]).len.sum().sort_values(ascending=False).head(8)
    for (sy, b), v in top.items():
        print(f"    {sy} {b}-{b + 10} Mb: {v / 1e6:.3f} Mb")

    # --- which reads
    newly = np.flatnonzero((st_base == "target") & (st_nohap == "contained"))
    culprit = np.zeros(n, bool)
    sys_, s_, e_, h_ = t.system.to_numpy(), t.start.to_numpy(), t.end.to_numpy(), t.hap.to_numpy()
    for r in nl.itertuples():
        m = ((sys_[newly] == r.system) & ((h_[newly] == r.hap) | (h_[newly] == "A"))
             & (s_[newly] < r.end) & (e_[newly] > r.start))
        culprit[newly[m]] = True
    print(f"\n== {len(newly)} reads contained only with nohap; culprits (on a newly lost stretch): "
          f"{culprit.sum()}")

    # their containment votes (as replayed with nohap)
    typ, lhs, rhs = c.type.to_numpy(), c.lhs.to_numpy(), c.rhs.to_numpy()
    sc = (lab == 1) | vote
    sc &= (typ == 1) | (typ == 2)
    a = np.where(typ == 1, lhs, rhs)[sc]
    b = np.where(typ == 1, rhs, lhs)[sc]
    own_hap = np.where(typ == 1, c.lhs_hap, c.rhs_hap)[sc]
    cont_hap = np.where(typ == 1, c.rhs_hap, c.lhs_hap)[sc]
    v = pd.DataFrame({"read": a, "container": b, "nohap": ~(lab[sc] == 1), "dip": c.dip_jaccard.to_numpy()[sc],
                      "own_hap": own_hap, "cont_hap": cont_hap})
    placed = t.placed.to_numpy()
    v["true"] = (placed[a] & placed[b] & (sys_[a] == sys_[b])
                 & ((h_[a] == h_[b]) | (h_[a] == "A") | (h_[b] == "A"))
                 & (s_[b] <= s_[a] + args.slack) & (e_[b] >= e_[a] - args.slack))
    v["other_hap"] = placed[a] & placed[b] & (h_[a] != h_[b]) & (h_[a] != "A") & (h_[b] != "A")
    v = v[np.isin(v.read, newly)]
    g = v.groupby("read").agg(votes=("nohap", "size"), nohap_votes=("nohap", "sum"),
                              true_votes=("true", "sum"), other_hap=("other_hap", "mean"),
                              dip_min=("dip", "min"), dip_max=("dip", "max"),
                              own_hap=("own_hap", "max"), cont_hap_max=("cont_hap", "max"))
    g["culprit"] = culprit[g.index]
    g["length"] = lengths[g.index]
    g["hor_percent"] = t.hor_percent.to_numpy()[g.index]
    g["truth_hap"] = h_[g.index]
    g["own_signal"] = g.own_hap > HAP
    g["cont_signal"] = g.cont_hap_max > HAP

    def describe(x):
        return (f"{len(x):7d} {x.votes.median():6.0f} {(x.true_votes == 0).mean():8.3f} "
                f"{x.other_hap.mean():9.3f} {x.dip_min.median():8.3f} {x.own_signal.mean():10.3f} "
                f"{x.cont_signal.mean():11.3f} {x.length.median() / 1e3:8.1f} "
                f"{(x.truth_hap == 'A').mean():6.3f}")
    print(f"\n{'':10s} {'reads':>7s} {'votes':>6s} {'no_true':>8s} {'other_hap':>9s} {'dip_min':>8s} "
          f"{'own_signal':>10s} {'cont_signal':>11s} {'len kb':>8s} {'hap A':>6s}")
    print(f"{'culprit':10s} " + describe(g[g.culprit]))
    print(f"{'harmless':10s} " + describe(g[~g.culprit]))
    print("  votes = containment candidates (median); no_true = share with no true same-hap container;"
          "\n  other_hap = mean share of votes from the other haplotype; own_signal / cont_signal = the"
          "\n  contained read / any container has haploid signal (> 0.0005); hap A = truth haplotype unknown")
    if mc is not None:
        g["mc"] = mc[g.index]
        print(f"\nmulti-copy fraction of the contained read ([{args.mc_lo}, {args.mc_hi}) of solid k-mers)")
        print(f"{'':10s} {'median':>7s} {'p75':>6s} {'p90':>6s}" + "".join(f" {'>' + str(x):>6s}" for x in (0.05, 0.1, 0.2, 0.3)))
        for lab_, x in (("culprit", g[g.culprit]), ("harmless", g[~g.culprit])):
            qq = x.mc.quantile([0.5, 0.75, 0.9]).tolist()
            print(f"{lab_:10s} {qq[0]:7.3f} {qq[1]:6.3f} {qq[2]:6.3f}"
                  + "".join(f" {(x.mc > y).mean():6.3f}" for y in (0.05, 0.1, 0.2, 0.3)))
        allp = t.placed.to_numpy() & t.system.isin(args.systems).to_numpy()
        print(f"all placed reads: median {np.median(mc[allp]):.3f}, share > 0.1: {(mc[allp] > 0.1).mean():.3f}")

    # --- vote filters (on the nohap votes only), replayed exactly
    own = np.where(typ == 1, c.lhs_hap, c.rhs_hap) > HAP
    cont = np.where(typ == 1, c.rhs_hap, c.lhs_hap) > HAP
    dip = c.dip_jaccard.to_numpy()
    filters = [("base (no nohap votes)", np.zeros_like(vote)), ("nohap 0.75 (v6)", vote)]
    filters += [(f"nohap, dip > {x}", vote & (dip > x)) for x in (0.8, 0.85, 0.9)]
    filters += [("nohap, contained read has no hap signal", vote & ~own),
                ("nohap, container has no hap signal", vote & ~cont),
                ("nohap, neither has hap signal", vote & ~own & ~cont)]
    # no chains: a nohap containment vote counts only if its container is not
    # contained itself (one pass over the nohap statuses; dovetails unchanged)
    container = np.where(typ == 1, rhs, lhs)
    cont_ok = (typ > 2) | (st_nohap[container] != "contained")
    filters += [("nohap, container not contained", vote & cont_ok)]
    st2, _ = statuses(c, lab, n, vote & cont_ok)
    cont_ok2 = (typ > 2) | (st2[container] != "contained")
    filters += [("nohap, container not contained (2 passes)", vote & cont_ok2)]
    if mc is not None:
        contained_read = np.where(typ == 1, lhs, rhs)
        for x in (0.05, 0.1, 0.2, 0.3):
            filters += [(f"nohap, contained read multi-copy <= {x}",
                         vote & ((typ > 2) | (mc[contained_read] <= x)))]
        for x in (0.1, 0.2):
            filters += [(f"nohap, both reads multi-copy <= {x}",
                         vote & (np.maximum(mc[lhs], mc[rhs]) <= x))]
    print(f"\n{'filter on the nohap votes':42s} {'targets':>8s} {'Gb':>6s} {'lost M Mb':>9s} "
          f"{'lost P Mb':>9s} {'gaps>=20kb M/P':>14s}")
    for name, vm in filters:
        st, _ = statuses(c, lab, n, vm)
        r = summary(t, st, args.systems, lengths)
        print(f"{name:42s} {r['targets']:8d} {r['Gb']:6.2f} {r['lost M Mb']:9.3f} {r['lost P Mb']:9.3f} "
              f"{r['gaps>=20kb M']:7d}/{r['gaps>=20kb P']:<6d}")
    g.to_csv(args.prefix + ".nohap_contained.tsv", sep="\t")
    nl.to_csv(args.prefix + ".newly_lost.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
