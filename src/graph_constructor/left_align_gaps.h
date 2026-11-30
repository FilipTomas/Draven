#ifndef RAVEN_LEFT_ALIGN_GAPS_H
#define RAVEN_LEFT_ALIGN_GAPS_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace raven {

// Expands a CIGAR of M/=/X/I/D operations into one character per column
// ('M' for an aligned pair, 'I', 'D'). Returns false on other operations.
inline bool ExpandCigar(const char *cigar, std::size_t len, std::vector<char> &ops) {
  ops.clear();
  std::uint64_t n = 0;
  for (std::size_t i = 0; i < len; ++i) {
    const char c = cigar[i];
    if (c >= '0' && c <= '9') {
      n = n * 10 + (c - '0');
      continue;
    }
    char op;
    if (c == 'M' || c == '=' || c == 'X') {
      op = 'M';
    } else if (c == 'I' || c == 'D') {
      op = c;
    } else {
      return false;
    }
    ops.insert(ops.end(), n, op);
    n = 0;
  }
  return n == 0;
}

// Run-length encodes expanded columns back into a CIGAR (M, I, D).
inline std::string CompressCigar(const std::vector<char> &ops) {
  std::string out;
  for (std::size_t i = 0; i < ops.size();) {
    std::size_t j = i;
    while (j < ops.size() && ops[j] == ops[i]) {
      ++j;
    }
    out += std::to_string(j - i);
    out += ops[i];
    i = j;
  }
  return out;
}

// Moves every indel to its leftmost position with the same alignment: a gap
// run slides one column left while the aligned pair before it can be moved
// after it with the same base on both sides, so every column keeps its match
// or mismatch status and the score is unchanged under any scoring. q and t
// are the aligned query and target segments (query already
// reverse-complemented for '-'). Equal-cost alignments otherwise place the
// same indel (e.g. in a homopolymer) at different columns in different reads,
// which scatters it in a pileup of the target. A gap never becomes the first
// column, so the alignment keeps its start. Returns the columns moved.
inline std::uint64_t LeftAlignGaps(const char *q, const char *t, std::vector<char> &ops) {
  std::uint64_t moved = 0;
  std::size_t qi = 0, ti = 0;  // query and target index at column c
  for (std::size_t c = 0; c < ops.size();) {
    const char op = ops[c];
    if (op == 'M') {
      ++qi;
      ++ti;
      ++c;
      continue;
    }
    std::size_t e = c;
    while (e < ops.size() && ops[e] == op) {
      ++e;
    }
    const std::size_t len = e - c;
    // a D run deletes t[ti, ti + len); an I run inserts q[qi, qi + len)
    std::size_t s = c, len_run = len;
    while (true) {
      while (s > 1 && ops[s - 1] == 'M' &&
             (op == 'D' ? t[ti - 1] == t[ti + len_run - 1]
                        : q[qi - 1] == q[qi + len_run - 1])) {
        ops[s - 1] = op;
        ops[s - 1 + len_run] = 'M';
        --s;
        --qi;
        --ti;
        ++moved;
      }
      // reached an earlier run of the same kind: the merged run may slide
      // further (otherwise a second pass would still move it)
      if (s == 0 || ops[s - 1] != op) {
        break;
      }
      std::size_t p = s;
      while (p > 0 && ops[p - 1] == op) {
        --p;
      }
      const std::size_t prev = s - p;
      if (op == 'D') {
        ti -= prev;
      } else {
        qi -= prev;
      }
      s = p;
      len_run += prev;
    }
    // continue at the first column after the (moved, maybe merged) run
    c = s + len_run;
    if (op == 'D') {
      ti += len_run;
    } else {
      qi += len_run;
    }
  }
  return moved;
}

// The highest-scoring stretch [*first, *last) of the columns, starting and
// ending on aligned pairs, under affine scoring: match +match, mismatch
// -mismatch, a gap run -(gap_open + gap_extend * length). With minimap2's ONT
// scores (2, 4, 4, 2) this drops low-identity ends, as minimap2's z-drop
// stops extending into them; draven otherwise aligns to the read ends
// whatever lies there. Returns the stretch's score (0 and an empty stretch
// if no aligned pair scores).
inline std::int64_t BestScoringStretch(const char *q, const char *t, const std::vector<char> &ops,
                                       std::size_t *first, std::size_t *last,
                                       int match = 2, int mismatch = 4, int gap_open = 4,
                                       int gap_extend = 2) {
  std::int64_t score = 0, best = 0, min_prefix = 0;
  bool have_start = false;
  std::size_t start = 0;
  *first = *last = 0;
  std::size_t qi = 0, ti = 0;
  for (std::size_t c = 0; c < ops.size(); ++c) {
    const char op = ops[c];
    if (op == 'M' && (!have_start || score < min_prefix)) {
      min_prefix = score;
      start = c;
      have_start = true;
    }
    if (op == 'M') {
      score += q[qi] == t[ti] ? match : -mismatch;
      ++qi;
      ++ti;
      if (score - min_prefix > best) {
        best = score - min_prefix;
        *first = start;
        *last = c + 1;
      }
    } else {
      score -= gap_extend + (c == 0 || ops[c - 1] != op ? gap_open : 0);
      if (op == 'I') {
        ++qi;
      } else {
        ++ti;
      }
    }
  }
  return best;
}

}  // namespace raven

#endif  // RAVEN_LEFT_ALIGN_GAPS_H
