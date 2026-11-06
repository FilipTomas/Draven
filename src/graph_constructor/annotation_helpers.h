
#ifndef RAVEN_SRC_GRAPH_CONSTRUCTOR_ANNOTATION_HELPERS_H_
#define RAVEN_SRC_GRAPH_CONSTRUCTOR_ANNOTATION_HELPERS_H_

#include <fstream>
#include <limits>
#include "../graph.hpp"
#include "overlap_helpers.h"
#include "edlib.h"

struct base_pile {
  std::uint32_t a;
  std::uint32_t c;
  std::uint32_t g;
  std::uint32_t t;
  std::uint32_t i;
  std::uint32_t d;
};

// NW alignment with path that gives up (editDistance -1) once the edit
// distance would exceed max_k; max_k < 0 means no limit. Like edlib's own
// k = -1 it doubles k until the edit distance fits, so an alignment under the
// cap comes out the same (edlib computes the path from the final edit
// distance, not from k). Unrelated sequence costs ~0.5 edits per base and,
// uncapped, close to quadratic time.
inline EdlibAlignResult capped_nw_align(
  const char *query, int query_len,
  const char *target, int target_len,
  std::int64_t max_k) {
  if (max_k < 0) {
    return edlibAlign(query, query_len, target, target_len,
        edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH, nullptr, 0));
  }
  // Each try that fails is a full banded pass, so a long piece starts near
  // its likely edit distance (an eighth of it) instead of at 64; the result
  // is the same for any k at or above the edit distance.
  const std::int64_t k_start =
      std::max<std::int64_t>(64, std::max(query_len, target_len) / 8);
  for (std::int64_t k = std::min(k_start, max_k);; k = std::min(2 * k, max_k)) {
    EdlibAlignResult result = edlibAlign(query, query_len, target, target_len,
        edlibNewAlignConfig(static_cast<int>(k), EDLIB_MODE_NW, EDLIB_TASK_PATH, nullptr, 0));
    if (result.status != EDLIB_STATUS_OK || result.editDistance >= 0 || k == max_k) {
      return result;
    }
    edlibFreeAlignResult(result);
  }
}

edlib_align edlib_wrapper(
  const std::string &lhs,
  const std::string &rhs,
  std::int64_t max_k = -1) {

  edlib_align alignment_result;

  EdlibAlignResult result = capped_nw_align(
    lhs.c_str(), lhs.size(),
    rhs.c_str(), rhs.size(),
    max_k); // align lhs and rhs

  if (result.status == EDLIB_STATUS_OK && result.editDistance >= 0) {
    alignment_result.cigar = edlibAlignmentToCigar(result.alignment, result.alignmentLength, EDLIB_CIGAR_STANDARD);
    alignment_result.edit_distance = result.editDistance;
    alignment_result.block_length = result.alignmentLength;
    alignment_result.matches = 0;
    for (int i = 0; i < result.alignmentLength; i++) {
      if (result.alignment[i] == 0) {
        ++alignment_result.matches;
      }
    }
    edlibFreeAlignResult(result);
    return alignment_result;
  } else {
    edlibFreeAlignResult(result);
    alignment_result.cigar = "";
    alignment_result.matches = 0;
    alignment_result.edit_distance = -1;
    alignment_result.block_length = 0;
    return alignment_result;
  }
}

// Whether the alignment path can go from `from` to `to` (local (lhs, rhs)
// positions) with no more diagonal shift than indel drift explains.
inline bool on_anchor_path(std::pair<std::uint32_t, std::uint32_t> from,
                           std::pair<std::uint32_t, std::uint32_t> to) {
  const std::int64_t dl = static_cast<std::int64_t>(to.first) - from.first;
  const std::int64_t dr = static_cast<std::int64_t>(to.second) - from.second;
  return std::abs(dl - dr) <= 32 + std::max(dl, dr) / 8;
}

// 2-bit packed k-mer (k <= 16) of s at pos, or false if it holds a base other
// than ACGT.
inline bool seed_kmer(const std::string &s, std::uint32_t pos, std::uint32_t k,
                      std::uint32_t *code) {
  std::uint32_t c = 0;
  for (std::uint32_t i = 0; i < k; ++i) {
    std::uint32_t b;
    switch (s[pos + i]) {
      case 'A': b = 0; break;
      case 'C': b = 1; break;
      case 'G': b = 2; break;
      case 'T': b = 3; break;
      default: return false;
    }
    c = (c << 2) | b;
  }
  *code = c;
  return true;
}

constexpr std::uint32_t kSeedK = 15;

// Extra anchors for a long stretch of the path between `from` and `to`
// (increasing local (lhs, rhs) positions, each a chain anchor or an overlap
// corner). Walking away from a chain anchor, about every `spacing` bases it
// takes an lhs k-mer that occurs exactly once in rhs near the current
// diagonal, confirmed by a second one on the same diagonal a few bases on.
// The match may be off the diagonal by what indel drift explains since the
// last anchor, no more: a walk that finds none within 4 * spacing stops there
// (a repeat, or a structural difference between the reads) and leaves the
// rest to NW, because a wider search latches onto another repeat copy. A
// stretch between two chain anchors is walked from both. A corner is only
// where the diagonal was extended to the read ends, so the path may reach it
// off by the drift (a terminal gap, trimmed later), and anchors walked from a
// chain anchor are kept however far the corner is off. A corner starts a walk
// only when the overlap has no chain anchor, with a wider window, and its
// anchors must then also fit the other corner. Returns the anchors in
// increasing order.
inline std::vector<std::pair<std::uint32_t, std::uint32_t>> seed_anchors(
  const std::string &lhs,
  const std::string &rhs,
  std::pair<std::uint32_t, std::uint32_t> from, bool from_anchor,
  std::pair<std::uint32_t, std::uint32_t> to, bool to_anchor,
  std::uint32_t spacing) {
  using Seeds = std::vector<std::pair<std::uint32_t, std::uint32_t>>;
  constexpr std::uint32_t k = kSeedK;
  constexpr std::int64_t kProbes = 8;      // lhs k-mers tried per step
  constexpr std::int64_t kProbeStep = 8;   // bases between them
  Seeds forward, backward;
  if (to.first < from.first + spacing + 2 * k ||
      to.second < from.second + spacing + 2 * k) {
    return forward;
  }
  const std::int64_t margin = spacing / 2;  // from the end a walk heads to
  const std::int64_t max_gap = 4 * static_cast<std::int64_t>(spacing);
  std::vector<std::uint32_t> window;  // rhs k-mers, ~0U if not ACGT

  // From (pl, pr) in direction dir, with k-mer starts in [x_lo, x_hi] and
  // [y_lo, y_hi], appending to `out` in walk order.
  auto walk = [&](std::int64_t pl, std::int64_t pr, bool reliable,
                  std::int64_t dir, std::int64_t x_lo, std::int64_t x_hi,
                  std::int64_t y_lo, std::int64_t y_hi, Seeds *out) {
    for (std::int64_t off = spacing; off <= max_gap;) {
      const std::int64_t x0 = pl + dir * off;
      if (x0 < x_lo || x0 > x_hi) {
        break;
      }
      // probes x0, x0 + 8, ... away from the current anchor: a match must be
      // within tol of the current diagonal and the only one within span
      std::int64_t xs[kProbes], acc_lo[kProbes], acc_hi[kProbes];
      std::int64_t uni_lo[kProbes], uni_hi[kProbes];
      std::int64_t n = 0, w_lo = y_hi + 1, w_hi = y_lo - 1;
      for (std::int64_t j = 0; j < kProbes; ++j) {
        const std::int64_t x = x0 + dir * j * kProbeStep;
        if (x < x_lo || x > x_hi) break;
        const std::int64_t dist = std::abs(x - pl);
        const std::int64_t tol = (reliable ? 16 : 48) + dist / 64;
        const std::int64_t span = std::max<std::int64_t>(2 * tol, 100);
        const std::int64_t y = pr + (x - pl);
        xs[n] = x;
        acc_lo[n] = std::max(y_lo, y - tol);
        acc_hi[n] = std::min(y_hi, y + tol);
        uni_lo[n] = std::max(y_lo, y - span);
        uni_hi[n] = std::min(y_hi, y + span);
        if (acc_lo[n] <= acc_hi[n]) {
          w_lo = std::min(w_lo, uni_lo[n]);
          w_hi = std::max(w_hi, uni_hi[n]);
        }
        ++n;
      }
      std::int64_t cand_x[kProbes], cand_y[kProbes];
      std::int64_t n_cand = 0;
      if (w_lo <= w_hi) {
        window.resize(w_hi - w_lo + 1);
        for (std::int64_t y = w_lo; y <= w_hi; ++y) {
          std::uint32_t code;
          window[y - w_lo] = seed_kmer(rhs, y, k, &code) ? code : ~0U;
        }
        for (std::int64_t j = 0; j < n; ++j) {
          std::uint32_t code;
          if (acc_lo[j] > acc_hi[j] || !seed_kmer(lhs, xs[j], k, &code)) continue;
          std::int64_t hit = -1, hits = 0;
          for (std::int64_t y = uni_lo[j]; y <= uni_hi[j]; ++y) {
            if (window[y - w_lo] == code) {
              hit = y;
              ++hits;
            }
          }
          if (hits == 1 && acc_lo[j] <= hit && hit <= acc_hi[j]) {
            cand_x[n_cand] = xs[j];
            cand_y[n_cand] = hit;
            ++n_cand;
          }
        }
      }
      // the first candidate (nearest the current anchor) that a later one
      // confirms on the same diagonal
      std::int64_t pick = -1;
      for (std::int64_t a = 0; a < n_cand && pick < 0; ++a) {
        for (std::int64_t b = a + 1; b < n_cand; ++b) {
          if (std::abs((cand_y[b] - cand_x[b]) - (cand_y[a] - cand_x[a])) <= 2) {
            pick = a;
            break;
          }
        }
      }
      if (pick < 0) {
        off += kProbes * kProbeStep;  // try a bit further on
        continue;
      }
      pl = cand_x[pick];
      pr = cand_y[pick];
      reliable = true;
      out->emplace_back(pl, pr);
      off = spacing;
    }
  };

  const std::int64_t x_min = from.first + 1, x_max = to.first - k;
  const std::int64_t y_min = from.second + 1, y_max = to.second - k;
  if (from_anchor || !to_anchor) {
    walk(from.first, from.second, from_anchor, 1, x_min, x_max - margin,
         y_min, y_max, &forward);
  }
  if (to_anchor) {
    // not back past the forward walk's last anchor
    const std::int64_t x_lo =
        (forward.empty() ? from.first : forward.back().first) + margin;
    const std::int64_t y_lo =
        forward.empty() ? y_min : forward.back().second + 1;
    walk(to.first, to.second, true, -1, x_lo, x_max, y_lo, y_max, &backward);
    std::reverse(backward.begin(), backward.end());
  }
  if (!from_anchor && !to_anchor) {
    // started at a corner: the anchors must also fit the other one
    while (!forward.empty() && !on_anchor_path(forward.back(), to)) {
      forward.pop_back();
    }
  }
  forward.insert(forward.end(), backward.begin(), backward.end());
  return forward;
}

constexpr std::int64_t kUnmatchedProbe = 256;      // lhs bases per probe
constexpr std::int64_t kUnmatchedStride = 1024;    // one probe per this many
constexpr std::int64_t kUnmatchedMinPiece = 4096;  // pieces shorter are not probed
constexpr double kUnmatchedRate = 0.35;            // edits per base

// Estimated edits NW would spend on the parts of a long piece (local (lhs,
// rhs) positions `from` to `to`, each a path anchor or an overlap corner)
// where the reads do not match at all, e.g. where an overlap was extended to
// the read ends past where they stop matching. One 256-base lhs probe per
// 1024 bases is aligned as an infix of the rhs around where the path should
// be (as far off as on_anchor_path allows from the piece's anchored ends,
// wider when it has none). A probe whose best placement costs more than
// kUnmatchedRate edits per base (unrelated sequence >= 0.44, true sequence at
// 15% error <= 0.2) is unmatched and stands for its stride at that rate; the
// others count nothing. Unrelated sequence costs NW ~0.52 per base, so the
// estimate stays below what NW would find. The estimate only grows with each
// probe, so once it exceeds stop_above that partial value is returned (the
// caller only needs to know it is over its budget); a piece ending at a read
// end is probed from that end, where the reads usually stop matching.
inline std::int64_t unmatched_edits(
  const std::string &lhs,
  const std::string &rhs,
  std::pair<std::uint32_t, std::uint32_t> from, bool from_anchor,
  std::pair<std::uint32_t, std::uint32_t> to, bool to_anchor,
  std::int64_t stop_above = std::numeric_limits<std::int64_t>::max()) {
  constexpr std::int64_t C = kUnmatchedProbe;
  constexpr std::int64_t S = kUnmatchedStride;
  const std::int64_t dl = static_cast<std::int64_t>(to.first) - from.first;
  const std::int64_t dr = static_cast<std::int64_t>(to.second) - from.second;
  const std::int64_t n = dl / S;
  if (n == 0 || dr <= 0) {
    return 0;
  }
  std::int64_t unmatched = 0;  // edits of the unmatched probes
  const bool from_end = from_anchor && !to_anchor;
  for (std::int64_t i = 0; i < n; ++i) {
    const std::int64_t j = from_end ? n - 1 - i : i;
    const std::int64_t x = from.first + j * S + (S - C) / 2;
    std::int64_t y, dist;  // where x should be in rhs, and how sure
    if (from_anchor && !to_anchor) {
      y = from.second + (x - from.first);
      dist = x - from.first;
    } else if (to_anchor && !from_anchor) {
      y = static_cast<std::int64_t>(to.second) - (to.first - x);
      dist = to.first - x;
    } else {
      y = from.second + (x - from.first) * dr / dl;
      dist = from_anchor ? std::min<std::int64_t>(x - from.first, to.first - x)
                         : std::max(dl, dr);
    }
    const std::int64_t tol = 64 + dist / 8;
    const std::int64_t lo = std::max<std::int64_t>(from.second, y - tol);
    const std::int64_t hi = std::min<std::int64_t>(to.second, y + C + tol);
    std::int64_t d = C / 2;
    if (hi > lo) {
      EdlibAlignResult r = edlibAlign(lhs.data() + x, C, rhs.data() + lo, hi - lo,
          edlibNewAlignConfig(C / 2, EDLIB_MODE_HW, EDLIB_TASK_DISTANCE, nullptr, 0));
      if (r.status == EDLIB_STATUS_OK && r.editDistance >= 0) {
        d = r.editDistance;
      }
      edlibFreeAlignResult(r);
    }
    if (d > kUnmatchedRate * C) {
      unmatched += d;
      if (unmatched * dl / (n * C) > stop_above) {
        break;
      }
    }
  }
  return unmatched * dl / (n * C);
}

// Global (NW) alignment pinned at exact k-mer anchors: lhs and rhs are aligned
// piece by piece between consecutive anchors (local (lhs, rhs) k-mer starts,
// increasing) and the pieces concatenated, so the cost grows with the pieces
// instead of the whole overlap. The path must also pass through both corners,
// so anchors are chained from (0, 0) and must reach (lhs.size(), rhs.size())
// with no more diagonal shift than indel drift explains; an anchor far off
// that path (e.g. from another repeat copy) would force a detour full NW does
// not take. Anchors that are out of order, out of range, not an exact k-mer
// match or off the path are skipped and counted in `rejected`. With
// seed_spacing > 0, stretches of at least twice it between consecutive
// anchors or corners get extra anchors from seed_anchors (counted in
// `seeded`). Without anchors this is edlib_wrapper. With max_edit_distance
// >= 0 it gives up (empty cigar) once the pieces' summed edit distance
// exceeds it: each piece gets the budget the earlier ones left. With
// early_reject it also gives up (and sets *rejected_early) when the
// unmatched_edits estimate of the long pieces, plus the exact edits of the
// others (aligned first), already exceeds it; otherwise the long pieces are
// aligned as usual, so an alignment it returns is the same either way.
inline edlib_align anchored_edlib_wrapper(
  const std::string &lhs,
  const std::string &rhs,
  const std::vector<std::pair<std::uint32_t, std::uint32_t>> &anchors,
  std::uint32_t k,
  std::int64_t max_edit_distance = -1,
  std::uint32_t *used = nullptr,
  std::uint32_t *rejected = nullptr,
  std::uint32_t seed_spacing = 0,
  std::uint32_t *seeded = nullptr,
  bool early_reject = false,
  bool *rejected_early = nullptr) {

  edlib_align alignment_result;
  alignment_result.cigar = "";
  alignment_result.matches = 0;
  alignment_result.edit_distance = -1;
  alignment_result.block_length = 0;

  std::vector<unsigned char> ops;  // edlib alignment ops of all pieces
  ops.reserve(lhs.size() + lhs.size() / 8);
  std::int64_t edit_distance = 0;

  // appends the ops of the piece from `from` to `to`
  auto align_piece = [&](std::pair<std::uint32_t, std::uint32_t> from,
                         std::pair<std::uint32_t, std::uint32_t> to) -> bool {
    const std::uint32_t lhs_len = to.first - from.first;
    const std::uint32_t rhs_len = to.second - from.second;
    if (lhs_len == 0 || rhs_len == 0) {  // pure gap
      ops.insert(ops.end(), lhs_len, EDLIB_EDOP_INSERT);
      ops.insert(ops.end(), rhs_len, EDLIB_EDOP_DELETE);
      edit_distance += lhs_len + rhs_len;
      if (max_edit_distance >= 0 && edit_distance > max_edit_distance) {
        return false;
      }
    } else {
      EdlibAlignResult result = capped_nw_align(
        lhs.data() + from.first, lhs_len,
        rhs.data() + from.second, rhs_len,
        max_edit_distance < 0 ? -1 : max_edit_distance - edit_distance);
      if (result.status != EDLIB_STATUS_OK || result.editDistance < 0) {
        edlibFreeAlignResult(result);
        return false;
      }
      ops.insert(ops.end(), result.alignment, result.alignment + result.alignmentLength);
      edit_distance += result.editDistance;
      edlibFreeAlignResult(result);
    }
    return true;
  };

  std::vector<std::pair<std::uint32_t, std::uint32_t>> path;
  path.reserve(anchors.size());
  std::pair<std::uint32_t, std::uint32_t> prev{0, 0};
  for (const auto &a : anchors) {
    if (a.first < prev.first || a.second < prev.second ||
        a.first + k > lhs.size() || a.second + k > rhs.size() ||
        !on_anchor_path(prev, a) ||
        lhs.compare(a.first, k, rhs, a.second, k) != 0) {
      continue;
    }
    path.push_back(a);
    prev = a;
  }
  const std::pair<std::uint32_t, std::uint32_t> end{lhs.size(), rhs.size()};
  while (!path.empty() && !on_anchor_path(path.back(), end)) {
    path.pop_back();
  }
  const std::uint32_t chain_anchors = path.size();

  if (seed_spacing > 0) {
    std::vector<std::pair<std::uint32_t, std::uint32_t>> seeded_path;
    seeded_path.reserve(path.size() + lhs.size() / seed_spacing);
    std::pair<std::uint32_t, std::uint32_t> from{0, 0};
    bool from_anchor = false;
    for (std::size_t i = 0; i <= path.size(); ++i) {
      const bool to_anchor = i < path.size();
      const auto to = to_anchor ? path[i] : end;
      if (std::min(to.first - from.first, to.second - from.second) >=
          2 * seed_spacing) {
        for (const auto &s : seed_anchors(lhs, rhs, from, from_anchor, to,
                                          to_anchor, seed_spacing)) {
          seeded_path.push_back(s);
        }
      }
      if (to_anchor) {
        seeded_path.push_back(to);
      }
      from = to;
      from_anchor = true;
    }
    if (seeded) *seeded = seeded_path.size() - path.size();
    path.swap(seeded_path);
  }

  // piece i runs from piece_from(i) to piece_to(i)
  auto piece_from = [&](std::size_t i) {
    return i == 0 ? std::pair<std::uint32_t, std::uint32_t>{0, 0} : path[i - 1];
  };
  auto piece_to = [&](std::size_t i) { return i < path.size() ? path[i] : end; };
  const std::size_t pieces = path.size() + 1;

  std::vector<std::int64_t> unmatched;  // per piece, if any is probed
  std::int64_t unmatched_total = 0;
  if (early_reject && max_edit_distance >= 0) {
    // probes only pay off where the long pieces could exceed the budget at
    // about half of it from the others (an estimate is <= 0.5 per base)
    std::int64_t long_bases = 0;
    for (std::size_t i = 0; i < pieces; ++i) {
      const auto from = piece_from(i), to = piece_to(i);
      if (std::min(to.first - from.first, to.second - from.second) >=
          kUnmatchedMinPiece) {
        long_bases += to.first - from.first;
      }
    }
    if (long_bases > max_edit_distance) {
      unmatched.assign(pieces, 0);
      for (std::size_t i = 0; i < pieces; ++i) {
        const auto from = piece_from(i), to = piece_to(i);
        if (std::min(to.first - from.first, to.second - from.second) >=
            kUnmatchedMinPiece) {
          unmatched[i] = unmatched_edits(lhs, rhs, from, i > 0, to,
                                         i < path.size(),
                                         max_edit_distance - unmatched_total);
          unmatched_total += unmatched[i];
          if (unmatched_total > max_edit_distance) {
            break;  // over the budget whatever the other pieces hold
          }
        }
      }
    }
    if (unmatched_total > max_edit_distance) {
      if (rejected_early) *rejected_early = true;
      return alignment_result;
    }
  }

  if (unmatched_total == 0) {
    for (std::size_t i = 0; i < pieces; ++i) {
      if (!align_piece(piece_from(i), piece_to(i))) {
        return alignment_result;
      }
    }
  } else {
    // pieces with unmatched parts last: each piece aligns the same in any
    // order once the total fits the budget (edlib's path depends only on
    // the edit distance), and the others' exact edits plus the estimate may
    // already show it will not
    std::vector<std::pair<std::size_t, std::size_t>> span(pieces);  // in ops
    for (int pass = 0; pass < 2; ++pass) {
      if (pass == 1 && edit_distance + unmatched_total > max_edit_distance) {
        if (rejected_early) *rejected_early = true;
        return alignment_result;
      }
      for (std::size_t i = 0; i < pieces; ++i) {
        if ((unmatched[i] > 0) != (pass == 1)) continue;
        span[i].first = ops.size();
        if (!align_piece(piece_from(i), piece_to(i))) {
          return alignment_result;
        }
        span[i].second = ops.size() - span[i].first;
      }
    }
    std::vector<unsigned char> ordered;
    ordered.reserve(ops.size());
    for (const auto &s : span) {
      ordered.insert(ordered.end(), ops.begin() + s.first,
                     ops.begin() + s.first + s.second);
    }
    ops.swap(ordered);
  }
  if (used) *used = chain_anchors;
  if (rejected) *rejected = anchors.size() - chain_anchors;

  char *cigar = edlibAlignmentToCigar(ops.data(), ops.size(), EDLIB_CIGAR_STANDARD);
  alignment_result.cigar = cigar;
  free(cigar);
  alignment_result.edit_distance = static_cast<std::int32_t>(edit_distance);
  alignment_result.block_length = ops.size();
  alignment_result.matches = std::count(ops.begin(), ops.end(), EDLIB_EDOP_MATCH);
  return alignment_result;
}

// Infix (HW) alignment: align `query` fully as an infix of `target`; the
// target's unaligned prefix/suffix are free. Returns the cigar of query vs the
// matched infix, plus that infix's [target_start, target_end] (inclusive)
// within `target`, so the caller can recover the exact target coordinates
// regardless of imprecision in the seed region it padded.
inline edlib_align edlib_wrapper_infix(
  const std::string &query,
  const std::string &target) {

  edlib_align alignment_result;

  EdlibAlignResult result = edlibAlign(
    query.c_str(), query.size(),
    target.c_str(), target.size(),
    edlibNewAlignConfig(-1, EDLIB_MODE_HW, EDLIB_TASK_PATH, nullptr, 0));

  if (result.status == EDLIB_STATUS_OK) {
    alignment_result.cigar = edlibAlignmentToCigar(result.alignment, result.alignmentLength, EDLIB_CIGAR_STANDARD);
    alignment_result.edit_distance = result.editDistance;
    alignment_result.block_length = result.alignmentLength;
    alignment_result.matches = 0;
    for (int i = 0; i < result.alignmentLength; i++) {
      if (result.alignment[i] == 0) {
        ++alignment_result.matches;
      }
    }
    alignment_result.target_end =
        (result.numLocations > 0 && result.endLocations != nullptr)
            ? result.endLocations[0]
            : static_cast<std::int32_t>(target.size()) - 1;
    alignment_result.target_start =
        (result.numLocations > 0 && result.startLocations != nullptr)
            ? result.startLocations[0]
            : 0;
    edlibFreeAlignResult(result);
    return alignment_result;
  } else {
    edlibFreeAlignResult(result);
    alignment_result.cigar = "";
    alignment_result.matches = 0;
    alignment_result.edit_distance = -1;
    alignment_result.block_length = 0;
    return alignment_result;
  }
}

void find_pairwise_alignment(std::uint32_t i,
                             std::vector<extended_overlap> &ovlps,
                             std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                             raven::Graph &graph) {
  for (auto &it : ovlps) {
    if (!overlap_update(it.overlap, graph)) {
      continue;
    }
    std::string lhs = sequences[i]->InflateData(it.overlap.lhs_begin, it.overlap.lhs_end - it.overlap.lhs_begin);
    biosoup::NucleicAcid rhs_{ "",
                               sequences[it.overlap.rhs_id]->InflateData(it.overlap.rhs_begin,
                                                                         it.overlap.rhs_end - it.overlap.rhs_begin) };

    if (!it.overlap.strand) rhs_.ReverseAndComplement();

    auto rhs = rhs_.InflateData();

    it.edlib_alignment = edlib_wrapper(lhs, rhs);
  }
}

void call_snps(std::uint32_t i,
               std::vector<extended_overlap> ovlps_final,
               std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
               raven::Graph &graph) {
  std::uint32_t seq_inflated_len = sequences[i]->inflated_len;
  std::vector<base_pile> base_pile_tmp(seq_inflated_len);
  std::vector<std::uint32_t> cov;

  for (auto &ovlp : ovlps_final) {
    if (!(ovlp.edlib_alignment.cigar.empty())) {
      std::uint32_t lhs_pos = ovlp.overlap.lhs_begin;
      std::uint32_t rhs_pos = 0;
      biosoup::NucleicAcid rhs{ "",
                                sequences[ovlp.overlap.rhs_id]->InflateData(ovlp.overlap.rhs_begin,
                                                                            ovlp.overlap.rhs_end
                                                                              - ovlp.overlap.rhs_begin) };
      if (!ovlp.overlap.strand) rhs.ReverseAndComplement();
      std::string rhs_tmp = rhs.InflateData();

      std::string edlib_alignment = cigar_to_edlib_alignment(ovlp.edlib_alignment.cigar);
      for (auto &edlib_align : edlib_alignment) {
        switch (edlib_align) {
          case 0:
          case 3: {
            switch (rhs_tmp[rhs_pos]) {
              case 'A':++base_pile_tmp[lhs_pos].a;
                break;
              case 'C':++base_pile_tmp[lhs_pos].c;
                break;
              case 'G':++base_pile_tmp[lhs_pos].g;
                break;
              case 'T':++base_pile_tmp[lhs_pos].t;
                break;
              default:break; // if they align
            }
            ++lhs_pos;
            ++rhs_pos;
            break;
          }
          case 1: {
            ++base_pile_tmp[lhs_pos].i;
            ++lhs_pos;
            break; // insertion on the left hand side
          }
          case 2: {
            if (!(lhs_pos >= base_pile_tmp.size())) {
              ++base_pile_tmp[lhs_pos].d;
            }
            ++rhs_pos;
            break; // deletion on the left hand side
          }
          default:break;
        }
      }
    }
  }

  for (const auto &jt : base_pile_tmp) {
    //cov.emplace_back(jt.a + jt.c + jt.g + jt.t);
    cov.emplace_back(jt.a + jt.c + jt.g + jt.t + jt.d + jt.i);
  }

  std::nth_element(cov.begin(), cov.begin() + cov.size() / 2, cov.end());
  double m = cov[cov.size() / 2] * 2. / 3.;

  std::size_t j = 0;
  for (const auto &jt : base_pile_tmp) {
    std::vector<double> counts = {
      static_cast<double>(jt.a),
      static_cast<double>(jt.c),
      static_cast<double>(jt.g),
      static_cast<double>(jt.t),
      static_cast<double>(jt.d),
      static_cast<double>(jt.i)
    };

    double sum = std::accumulate(counts.begin(), counts.end(), 0);

    if (raven::use_frequencies) {
      for (auto &kt : counts) {
        kt /= sum;
      }
    }

    if (sum > m) {
      std::size_t variants = 0;
      for (const auto &it : counts) {
        if (raven::use_frequencies) {
          if (raven::freq_low_th < it && it < raven::freq_high_th) {
            ++variants;
          }
        } else {
          if (it > raven::variant_call_th) {
            ++variants;
          }
        }
      }
      if (variants > 1) graph.annotations_[i].emplace(j);
    }
    ++j;
  }
}

std::unordered_set<std::uint32_t> annotation_extract(
  std::uint32_t i,
  std::uint32_t begin,
  std::uint32_t end,
  std::uint32_t len,
  bool strand, raven::Graph &graph) {
  std::unordered_set<std::uint32_t> dst;
  if (graph.annotations_[i].empty()) {
    return dst;
  }
  for (const auto &it : graph.annotations_[i]) {
    if (begin <= it && it <= end) {
      dst.emplace(strand ? it : len - 1 - it);
    }
  }
  return dst;
}

#endif //RAVEN_SRC_GRAPH_CONSTRUCTOR_ANNOTATION_HELPERS_H_
