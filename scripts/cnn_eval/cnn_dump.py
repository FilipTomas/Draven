"""Reader for draven's --dump-cnn file.

Layout (little-endian):
  header:  8 B magic "DCNNv1\\0\\0", u32 k, u32 window, f32 g[2]
  per read:
    u32 name_len, name
    u32 read_len, sequence (ACGT, as draven saw it: N became A)
    u32 n_pos  (= read_len - k + 1; position p is the k-mer starting at p)
    u16 count[n_pos]    k-mer count before the CNN's 200 clip (saturated)
    u8  avg_q[n_pos]    average base quality of the k-mer
    u8  min_q[n_pos]    minimum base quality of the k-mer
    u32 n_win, u8 cls[n_win]   CNN class per window: 0 D, 1 H, 2 E
    u8  is_hor
Reads are in completion order, not input order.
"""
import mmap
import struct
import sys
from dataclasses import dataclass

import numpy as np

CLASS_NAMES = "DHE"


@dataclass
class Header:
    k: int
    window: int
    g: tuple


@dataclass
class Record:
    name: str
    seq: bytes
    count: np.ndarray
    avg_q: np.ndarray
    min_q: np.ndarray
    cls: np.ndarray
    is_hor: bool


def read_dump(path):
    """Yields the header, then each Record (arrays are views into the map)."""
    with open(path, "rb") as f:
        mm = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
    buf = memoryview(mm)
    if bytes(buf[:6]) != b"DCNNv1":
        raise ValueError(f"{path}: not a --dump-cnn file")
    k, window = struct.unpack_from("<II", buf, 8)
    g = struct.unpack_from("<ff", buf, 16)
    yield Header(k, window, g)
    off, end = 24, len(buf)
    u32 = struct.Struct("<I")
    while off < end:
        (name_len,) = u32.unpack_from(buf, off); off += 4
        name = bytes(buf[off:off + name_len]).decode(); off += name_len
        (read_len,) = u32.unpack_from(buf, off); off += 4
        seq = buf[off:off + read_len]; off += read_len
        (n_pos,) = u32.unpack_from(buf, off); off += 4
        count = np.frombuffer(buf, np.uint16, n_pos, off); off += 2 * n_pos
        avg_q = np.frombuffer(buf, np.uint8, n_pos, off); off += n_pos
        min_q = np.frombuffer(buf, np.uint8, n_pos, off); off += n_pos
        (n_win,) = u32.unpack_from(buf, off); off += 4
        cls = np.frombuffer(buf, np.uint8, n_win, off); off += n_win
        is_hor = buf[off] != 0; off += 1
        yield Record(name, seq, count, avg_q, min_q, cls, is_hor)


if __name__ == "__main__":
    it = read_dump(sys.argv[1])
    h = next(it)
    print(f"k={h.k} window={h.window} g={h.g}")
    n = bases = 0
    cls_total = np.zeros(3, np.int64)
    for r in it:
        n += 1
        bases += len(r.seq)
        cls_total += np.bincount(r.cls, minlength=3)[:3]
    frac = cls_total / max(cls_total.sum(), 1)
    print(f"{n} reads, {bases / 1e9:.3f} Gb; windows "
          + " ".join(f"{c} {x:.4f}" for c, x in zip(CLASS_NAMES, frac)))
