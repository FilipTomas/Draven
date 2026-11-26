#!/usr/bin/env python3
"""Aligner test: the same HERRO batches (clusters, reads, read pairs) with the
pairs realigned by minimap2, using the HERRO baseline settings, instead of
draven's edlib alignments.

  realign_batches.py ROOT TMP_DIR [--aln-dir alignments_mm2aln] [--jobs 4]
                     [--threads 16] [--minimap2 PATH] [--batches batch_00000 ...]

ROOT holds prepare_herro_graph_cpu_v3.sh batches (batch_NNNNN/ with
cluster.tsv, reads.fastq, alignments/000.oec.zst). An .oec.zst is zstd text:
the number of core targets, their names, then PAF lines (12 columns + cg:Z),
query = support read, target = core read. Per batch, minimap2 maps every read
of the batch to its core targets; of its records, only the draven pairs
(query, target) are kept, the first one per pair as HERRO does (overlaps.rs
parse_paf). They go to ROOT/batch_NNNNN/<aln-dir>/000.oec.zst, next to the
original alignments/ (the share has no symlinks, and copying reads.fastq is
~250 GB): run HERRO with --read-alns <aln-dir> and another output name.

ROOT/<aln-dir>_stats.tsv, per batch: draven pairs, pairs minimap2 also aligned, and for
those, the summed target span, matches and block length of both alignments.
"""
import argparse
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

# HERRO baseline (mm2_test/mm2.log) without -K and -t
MM2_ARGS = ["-c", "-x", "ava-ont", "-k25", "-w17", "-e200", "-r150", "-m4000", "-z200",
            "--dual=yes"]


def read_oec(path):
    """Core target names and {(query, target): (tstart, tend, matches, block)}."""
    p = subprocess.Popen(["zstd", "-dc", path], stdout=subprocess.PIPE)
    f = p.stdout
    n = int(f.readline())
    core = [f.readline().rstrip(b"\n") for _ in range(n)]
    pairs = {}
    for line in f:
        v = line.split(b"\t", 12)
        key = (v[0], v[5])
        if key not in pairs:
            pairs[key] = (int(v[7]), int(v[8]), int(v[9]), int(v[10]))
    if p.wait() != 0:
        raise RuntimeError(f"zstd -dc {path} failed")
    return core, pairs


def extract_targets(fastq, names, out_fa):
    want = set(names)
    found = 0
    with open(fastq, "rb") as f, open(out_fa, "wb") as o:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline()
            f.readline()
            f.readline()
            name = h[1:].split()[0]
            if name in want:
                o.write(b">" + name + b"\n" + s)
                found += 1
    return found


def run_batch(name, args):
    src = os.path.join(args.root, name)
    out = os.path.join(src, args.aln_dir)
    tmp = os.path.join(args.tmp, name)
    done = os.path.join(out, ".realign_done")
    if os.path.exists(done):
        return open(done).read()
    os.makedirs(out, exist_ok=True)
    os.makedirs(tmp, exist_ok=True)
    core, pairs = read_oec(os.path.join(src, "alignments", "000.oec.zst"))
    fastq = os.path.join(src, "reads.fastq")
    targets_fa = os.path.join(tmp, "targets.fa")
    if extract_targets(fastq, core, targets_fa) != len(core):
        raise RuntimeError(f"{name}: not every core target is in reads.fastq")
    mm2_paf = os.path.join(tmp, "mm2.paf")
    with open(mm2_paf, "wb") as o, open(os.path.join(out, "minimap2.log"), "wb") as e:
        subprocess.run([args.minimap2, "-t", str(args.threads)] + MM2_ARGS + args.mm2_extra.split()
                       + [targets_fa, fastq],
                       stdout=o, stderr=e, check=True)
    # first minimap2 record per draven pair, as HERRO would read it
    dest = os.path.join(out, "000.oec.zst")
    z = subprocess.Popen(f"zstd -q -1 -c > '{dest}.part'", shell=True, stdin=subprocess.PIPE)
    z.stdin.write(f"{len(core)}\n".encode())
    for c in core:
        z.stdin.write(c + b"\n")
    seen = set()
    records = 0
    d_span = d_match = d_block = m_span = m_match = m_block = 0
    with open(mm2_paf, "rb") as f:
        for line in f:
            records += 1
            v = line.rstrip(b"\n").split(b"\t")
            key = (v[0], v[5])
            if key in seen or key not in pairs:
                continue
            seen.add(key)
            cg = next(x for x in v[12:] if x.startswith(b"cg:Z:"))
            z.stdin.write(b"\t".join(v[:12]) + b"\t" + cg + b"\n")
            ts, te, mt, bl = pairs[key]
            d_span += te - ts; d_match += mt; d_block += bl
            m_span += int(v[8]) - int(v[7]); m_match += int(v[9]); m_block += int(v[10])
    z.stdin.close()
    if z.wait() != 0:
        raise RuntimeError(f"{name}: zstd failed")
    os.replace(dest + ".part", dest)
    shutil.rmtree(tmp)
    row = (f"{name}\t{len(core)}\t{len(pairs)}\t{len(seen)}\t{records}\t{d_span}\t{d_match}\t"
           f"{d_block}\t{m_span}\t{m_match}\t{m_block}\n")
    with open(done, "w") as o:
        o.write(row)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("tmp")
    ap.add_argument("--aln-dir", default="alignments_mm2aln")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--minimap2", default="minimap2")
    # e.g. "-U 10,376": cap the repeat cutoff at the baseline's (a small,
    # satellite-rich batch index can raise it to thousands: days per batch)
    ap.add_argument("--mm2-extra", default="")
    ap.add_argument("--batches", nargs="*")
    args = ap.parse_args()
    batches = args.batches or sorted(d for d in os.listdir(args.root) if d.startswith("batch_"))
    header = ("batch\ttargets\tdraven_pairs\trealigned_pairs\tmm2_records\tdraven_span\t"
              "draven_matches\tdraven_block\tmm2_span\tmm2_matches\tmm2_block\n")
    with ThreadPoolExecutor(args.jobs) as ex:
        rows = list(ex.map(lambda b: run_batch(b, args), batches))
    with open(os.path.join(args.root, args.aln_dir + "_stats.tsv"), "w") as o:
        o.write(header)
        o.writelines(rows)
    tot = [sum(int(r.split("\t")[i]) for r in rows) for i in range(1, 11)]
    print(f"{len(rows)} batches: {tot[1]} draven pairs, {tot[2]} realigned by minimap2 "
          f"({tot[2] / tot[1]:.4f}); on those, identity (matches/block) draven "
          f"{tot[5] / tot[6]:.4f} vs minimap2 {tot[8] / tot[9]:.4f}, target span minimap2/draven "
          f"{tot[7] / tot[4]:.4f}")


if __name__ == "__main__":
    sys.exit(main())
