"""Inference-time what-ifs for draven's CNN on a --dump-cnn file with
kmer_truth labels: rescale the k-mer counts (e.g. toward the simulated
training data's peaks) and/or add a bias to the haploid logit before argmax.
Scores windows against the training-label truth (see cnn_eval.py).

  python cnn_sweep.py <cnn_dump.bin> <reads.truth> --model model.ts.pt
         [--scales 1 0.67] [--h-bias 0 0.5 1 2] [--g D H] [--max-reads N]
"""
import argparse

import numpy as np

from cnn_dump import read_dump
from cnn_eval import read_truth, truth_classes, window_features


def window_truth(tc, n_win):
    n = len(tc)
    starts = np.arange(n_win) * 10
    sizes = np.minimum(starts + 10, n) - starts
    any_e = np.add.reduceat((tc == 2).astype(np.int64), starts) > 0
    frac_h = np.add.reduceat((tc == 1).astype(np.int64), starts) / sizes
    return np.where(any_e, 2, np.where(frac_h >= 0.6, 1, 0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("truth")
    ap.add_argument("--model", required=True)
    ap.add_argument("--scales", type=float, nargs="+", default=[1.0])
    ap.add_argument("--h-bias", type=float, nargs="+", default=[0.0])
    ap.add_argument("--g", type=float, nargs=2)
    ap.add_argument("--max-reads", type=int, default=0)
    ap.add_argument("--threads", type=int, default=32)
    args = ap.parse_args()

    import torch
    torch.set_num_threads(args.threads)
    model = torch.jit.load(args.model, map_location="cpu").eval()

    truth = dict(read_truth(args.truth))
    it = read_dump(args.dump)
    header = next(it)
    g = torch.tensor([args.g if args.g else header.g], dtype=torch.float32)
    bias = np.array(args.h_bias, np.float32)
    # [scale][bias][truth][pred]
    conf = np.zeros((len(args.scales), len(bias), 3, 3), np.int64)
    dumped = np.zeros((3, 3), np.int64)
    reads = 0
    for rec in it:
        if args.max_reads and reads >= args.max_reads:
            break
        t = truth.get(rec.name)
        if t is None or len(rec.cls) == 0:
            continue
        reads += 1
        tc, _ = truth_classes(t)
        wt = window_truth(tc, len(rec.cls))
        dumped += np.bincount(wt * 3 + rec.cls, minlength=9).reshape(3, 3)
        for si, s in enumerate(args.scales):
            count = rec.count if s == 1.0 else np.rint(rec.count * s)
            x = window_features(count, rec.avg_q, rec.min_q)
            with torch.inference_mode():
                logits = model(torch.from_numpy(x)[None], g)[0].numpy()  # [3, L]
            for bi, b in enumerate(bias):
                lg = logits.copy()
                lg[1] += b
                pred = lg.argmax(0)
                conf[si, bi] += np.bincount(wt * 3 + pred, minlength=9).reshape(3, 3)

    def row(m):
        h_rec = m[1, 1] / max(m[1].sum(), 1)
        h_prec = m[1, 1] / max(m[:, 1].sum(), 1)
        f1 = 2 * h_rec * h_prec / max(h_rec + h_prec, 1e-12)
        return (f"{h_rec:7.4f} {h_prec:7.4f} {f1:7.4f} {m[0, 0] / max(m[0].sum(), 1):7.4f} "
                f"{m[0, 1] / max(m[0].sum(), 1):7.4f} {m[2, 2] / max(m[2].sum(), 1):7.4f} "
                f"{m[:, 1].sum() / max(m.sum(), 1):8.5f} {m[1].sum() / max(m.sum(), 1):8.5f}")

    print(f"{reads} reads, g={g.tolist()[0]}; windows, training-label truth")
    print("scale  h_bias  H_rec   H_prec  H_F1    D_rec   D->H    E_rec   predH%   trueH%")
    print("dumped        " + row(dumped))
    for si, s in enumerate(args.scales):
        for bi, b in enumerate(bias):
            print(f"{s:5.3f} {b:6.2f}  " + row(conf[si, bi]))


if __name__ == "__main__":
    main()
