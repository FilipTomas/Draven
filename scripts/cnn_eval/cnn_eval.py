"""Score draven's CNN k-mer classes (--dump-cnn) against assembly k-mer truth
(kmer_truth). Python with numpy (and torch for --rerun).

  python cnn_eval.py <cnn_dump.bin> <reads.truth> [--rerun model.ts.pt]
         [--count-scale X] [--g D H] [--max-reads N] [--out-prefix P]

Truth per position, from the read k-mer's copies in each haplotype: E absent
from both, H present in one, D present in both (the labels CNNONT trained
on); "repeat" if either haplotype has more than one copy. The CNN classifies
windows of 10 positions (k-mers). A window's truth follows the training
labels (Herro_assembly_tools batching_multithread_avg_min.py): E if any of
its positions is E, else H if >= 60% of them are H, else D. For the
position-level view every position gets its window's class.

--rerun runs a TorchScript CNN on the dumped inputs (optionally with counts
scaled by --count-scale and global inputs --g) instead of using the dumped
classes; without changes it must reproduce them (reported).
"""
import argparse
import sys
from collections import defaultdict

import numpy as np

from cnn_dump import read_dump

NAMES = "DHE"  # CNN class ids 0, 1, 2
COUNT_BINS = [0, 2, 6, 11, 16, 21, 26, 31, 41, 51, 76, 101, 201, 1001, 10**9]


def read_truth(path):
    import mmap
    with open(path, "rb") as f:
        data = memoryview(mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ))
    if bytes(data[:6]) != b"KTRUv1":
        raise ValueError(f"{path}: not a kmer_truth file")
    off = 12
    while off < len(data):
        name_len = int.from_bytes(bytes(data[off:off + 4]), "little"); off += 4
        name = bytes(data[off:off + name_len]).decode(); off += name_len
        n_pos = int.from_bytes(bytes(data[off:off + 4]), "little"); off += 4
        yield name, np.frombuffer(data, np.uint8, n_pos, off)
        off += n_pos


def truth_classes(t):
    mat, pat = t >> 4, t & 15
    cls = np.full(len(t), 2, np.int64)  # E
    cls[(mat > 0) & (pat > 0)] = 0      # D
    cls[(mat > 0) ^ (pat > 0)] = 1      # H
    repeat = (mat > 1) | (pat > 1)
    return cls, repeat


def window_features(count, avg_q, min_q, window=10):
    """ComputeWindowFeaturesInference: 12 x n_win, counts clipped at 200."""
    m = np.minimum(count.astype(np.float32), 200.0)
    chans = []
    n = len(m)
    n_win = (n + window - 1) // window
    pad = n_win * window - n
    for v in (m, avg_q.astype(np.float32), min_q.astype(np.float32)):
        x = np.concatenate([v, np.full(pad, np.nan, np.float32)]).reshape(n_win, window)
        chans += [np.nanmin(x, 1), np.nanmax(x, 1), np.nanmean(x, 1), np.nanmedian(x, 1)]
    return np.stack(chans).astype(np.float32)


class Rerun:
    def __init__(self, path, g, count_scale):
        import torch
        torch.set_num_threads(16)
        self.torch = torch
        self.model = torch.jit.load(path, map_location="cpu").eval()
        self.g = torch.tensor([g], dtype=torch.float32)
        self.count_scale = count_scale

    def __call__(self, rec):
        count = rec.count
        if self.count_scale != 1.0:
            count = np.rint(count * self.count_scale)
        x = window_features(count, rec.avg_q, rec.min_q)
        with self.torch.inference_mode():
            logits = self.model(self.torch.from_numpy(x)[None], self.g)
        return logits.argmax(1)[0].numpy().astype(np.uint8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("truth")
    ap.add_argument("--rerun")
    ap.add_argument("--count-scale", type=float, default=1.0)
    ap.add_argument("--g", type=float, nargs=2)
    ap.add_argument("--max-reads", type=int, default=0)
    args = ap.parse_args()

    truth = dict(read_truth(args.truth))
    it = read_dump(args.dump)
    header = next(it)
    rerun = None
    if args.rerun:
        g = args.g if args.g else header.g
        rerun = Rerun(args.rerun, g, args.count_scale)
        print(f"rerun {args.rerun} g={g} count_scale={args.count_scale}")
    else:
        print(f"dumped classes, g={header.g}")

    conf = np.zeros((2, 3, 3), np.int64)            # [repeat][truth][pred]
    conf_bin = np.zeros((len(COUNT_BINS) - 1, 3, 3), np.int64)
    win_conf = np.zeros((3, 3), np.int64)           # window majority truth
    count_hist = defaultdict(lambda: np.zeros(202, np.int64))  # truth class
    hor_conf = np.zeros((3, 3), np.int64)
    reads = same_as_dump = 0
    for rec in it:
        if args.max_reads and reads >= args.max_reads:
            break
        t = truth.get(rec.name)
        if t is None or len(rec.cls) == 0:
            continue
        reads += 1
        cls = rec.cls
        if rerun is not None:
            cls = rerun(rec)
            same_as_dump += np.array_equal(cls, rec.cls)
        n = len(rec.count)
        pred = np.repeat(cls.astype(np.int64), 10)[:n]
        tc, rep = truth_classes(t)
        idx = tc * 3 + pred
        conf[0] += np.bincount(idx[~rep], minlength=9).reshape(3, 3)
        conf[1] += np.bincount(idx[rep], minlength=9).reshape(3, 3)
        b = np.searchsorted(COUNT_BINS, rec.count, side="right") - 1
        conf_bin += np.bincount(b * 9 + idx, minlength=conf_bin.size).reshape(conf_bin.shape)
        if rec.is_hor:
            hor_conf += np.bincount(idx, minlength=9).reshape(3, 3)
        # window truth as in training: E if any E, H if >= 60% H, else D
        n_win = len(cls)
        starts = np.arange(n_win) * 10
        sizes = np.minimum(starts + 10, n) - starts
        any_e = np.add.reduceat((tc == 2).astype(np.int64), starts) > 0
        frac_h = np.add.reduceat((tc == 1).astype(np.int64), starts) / sizes
        wt = np.where(any_e, 2, np.where(frac_h >= 0.6, 1, 0))
        win_conf += np.bincount(wt * 3 + cls, minlength=9).reshape(3, 3)
        for c in range(3):
            sel = (tc == c) & ~rep
            count_hist[c] += np.bincount(np.minimum(rec.count[sel], 201), minlength=202)

    print(f"{reads} reads scored" + (f", {same_as_dump} with classes identical to the dump" if rerun else ""))

    def report(m, title, unit="positions"):
        tot = m.sum()
        print(f"\n{title}: {tot} {unit}")
        print("truth\\pred      D        H        E     | share   recall")
        for i in range(3):
            row = m[i]
            print(f"  {NAMES[i]}    " + " ".join(f"{x / max(row.sum(), 1):8.4f}" for x in row)
                  + f"  | {row.sum() / max(tot, 1):.4f}  {row[i] / max(row.sum(), 1):.4f}")
        prec = [m[i, i] / max(m[:, i].sum(), 1) for i in range(3)]
        print("  precision " + " ".join(f"{NAMES[i]} {prec[i]:.4f}" for i in range(3))
              + f"   accuracy {np.trace(m) / max(tot, 1):.4f}")

    report(win_conf, "WINDOWS, training-label truth (what the CNN predicts)", "windows")
    report(conf.sum(0), "positions, all (each position takes its window's class)")
    report(conf[0], "positions, single-copy k-mers")
    report(conf[1], "positions, repeat k-mers (> 1 copy in a haplotype)")
    if hor_conf.sum():
        report(hor_conf, "positions in HOR reads")

    print("\nsingle-copy k-mers by read k-mer count: share of truth class predicted as each")
    print("count      n_H    H->D   H->H   H->E  |    n_D    D->D   D->H   D->E  |    n_E    E->E")
    for bi in range(len(COUNT_BINS) - 1):
        m = conf_bin[bi]
        if m.sum() == 0:
            continue
        lo, hi = COUNT_BINS[bi], COUNT_BINS[bi + 1] - 1
        h, d, e = m[1], m[0], m[2]
        f = lambda r: [x / max(r.sum(), 1) for x in r]
        print(f"{lo:>4}-{hi:<5} {h.sum():8d} " + " ".join(f"{x:6.3f}" for x in f(h))
              + f"  | {d.sum():8d} " + " ".join(f"{x:6.3f}" for x in f(d))
              + f"  | {e.sum():8d} {f(e)[2]:6.3f}")

    print("\nread k-mer count of single-copy truth classes: median (IQR)")
    for c in range(3):
        h = count_hist[c]
        if h.sum() == 0:
            continue
        cdf = np.cumsum(h) / h.sum()
        q = [int(np.searchsorted(cdf, x)) for x in (0.25, 0.5, 0.75)]
        print(f"  {NAMES[c]}: {q[1]} ({q[0]}-{q[2]}), n = {h.sum()}")


if __name__ == "__main__":
    sys.exit(main())
