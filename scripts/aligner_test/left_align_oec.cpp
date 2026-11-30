// Aligner test: the same HERRO batch alignments with every indel moved to its
// leftmost equal-score position (raven::LeftAlignGaps), to see whether gap
// placement explains part of HERRO's lower accuracy on draven's alignments.
//
//   left_align_oec <reads.fastq> <in.oec.zst> <out.oec.zst> [--trim]
//
// --trim: also keep only each alignment's highest-scoring stretch under
// minimap2's ONT scores (raven::BestScoringStretch), i.e. drop low-identity
// ends that draven's end-to-end alignment includes; the PAF coordinates,
// matches and block length are updated. Adds to the stats line: records
// trimmed, target bases trimmed, target bases before, trimmed columns,
// matches in the trimmed columns.
//
// An .oec.zst is zstd text: the number of core targets, their names, then PAF
// lines (12 columns + cg:Z), query = support read, target = core read; for
// '-' the CIGAR is on the target's forward strand against the reverse
// complement of the query (PAF). Each record is checked: the CIGAR must
// consume exactly the PAF spans, and the matches and mismatches must be the
// same before and after (the PAF columns are kept). Prints one stats line:
// records, records with moved gaps, columns moved, records whose counted
// matches equal PAF column 10, failures.
//
// Build: g++ -O2 -std=c++17 -I../../src/graph_constructor left_align_oec.cpp -o left_align_oec

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

#include "left_align_gaps.h"

static std::string RevComp(const std::string &s) {
  std::string r(s.rbegin(), s.rend());
  for (auto &c : r) {
    switch (c) {
      case 'A': c = 'T'; break;
      case 'C': c = 'G'; break;
      case 'G': c = 'C'; break;
      case 'T': c = 'A'; break;
      default: c = 'N';
    }
  }
  return r;
}

static bool ReadLine(FILE *f, std::string &line) {
  line.clear();
  char buf[1 << 16];
  while (std::fgets(buf, sizeof(buf), f)) {
    line += buf;
    if (!line.empty() && line.back() == '\n') {
      line.pop_back();
      return true;
    }
  }
  return !line.empty();
}

// matches and mismatches over the aligned columns
static void Count(const char *q, const char *t, const std::vector<char> &ops,
                  std::uint64_t &match, std::uint64_t &mismatch) {
  match = mismatch = 0;
  std::size_t qi = 0, ti = 0;
  for (char op : ops) {
    if (op == 'M') {
      (q[qi] == t[ti] ? match : mismatch)++;
      ++qi;
      ++ti;
    } else if (op == 'I') {
      ++qi;
    } else {
      ++ti;
    }
  }
}

int main(int argc, char **argv) {
  const bool trim = argc == 5 && std::strcmp(argv[4], "--trim") == 0;
  if (argc != 4 && !trim) {
    std::cerr << "usage: left_align_oec <reads.fastq> <in.oec.zst> <out.oec.zst> [--trim]"
              << std::endl;
    return 2;
  }
  std::unordered_map<std::string, std::string> reads;
  {
    FILE *f = std::fopen(argv[1], "r");
    if (!f) {
      std::cerr << "cannot open " << argv[1] << std::endl;
      return 1;
    }
    std::string h, s, p, ql;
    while (ReadLine(f, h) && ReadLine(f, s) && ReadLine(f, p) && ReadLine(f, ql)) {
      const std::size_t end = h.find_first_of(" \t");
      reads.emplace(h.substr(1, end == std::string::npos ? std::string::npos : end - 1),
                    std::move(s));
    }
    std::fclose(f);
  }
  const std::string in_cmd = std::string("zstd -dc '") + argv[2] + "'";
  const std::string out_cmd = std::string("zstd -q -1 -c > '") + argv[3] + "'";
  FILE *in = popen(in_cmd.c_str(), "r");
  FILE *out = popen(out_cmd.c_str(), "w");
  if (!in || !out) {
    std::cerr << "cannot start zstd" << std::endl;
    return 1;
  }
  std::string line;
  ReadLine(in, line);
  const long n_core = std::atol(line.c_str());
  std::fputs((line + "\n").c_str(), out);
  for (long i = 0; i < n_core && ReadLine(in, line); ++i) {
    std::fputs((line + "\n").c_str(), out);
  }
  std::uint64_t records = 0, changed = 0, moved = 0, match_ok = 0, failed = 0;
  std::uint64_t trimmed = 0, trimmed_t = 0, total_t = 0, trimmed_cols = 0, trimmed_match = 0;
  std::vector<char> ops;
  std::vector<std::string> v;
  while (ReadLine(in, line)) {
    ++records;
    v.clear();
    std::size_t a = 0;
    for (int k = 0; k < 12; ++k) {
      const std::size_t b = line.find('\t', a);
      v.push_back(line.substr(a, b - a));
      a = b + 1;
    }
    const std::size_t cg = line.find("cg:Z:");
    const std::size_t cg_end = line.find('\t', cg);
    const std::string cigar = line.substr(cg + 5, cg_end == std::string::npos ? std::string::npos
                                                                                : cg_end - cg - 5);
    auto qit = reads.find(v[0]);
    auto tit = reads.find(v[5]);
    bool ok = qit != reads.end() && tit != reads.end() &&
              raven::ExpandCigar(cigar.data(), cigar.size(), ops);
    std::string q, t;
    if (ok) {
      const long qs = std::atol(v[2].c_str()), qe = std::atol(v[3].c_str());
      const long ts = std::atol(v[7].c_str()), te = std::atol(v[8].c_str());
      q = qit->second.substr(qs, qe - qs);
      if (v[4] == "-") {
        q = RevComp(q);
      }
      t = tit->second.substr(ts, te - ts);
      std::size_t nq = 0, nt = 0;
      for (char op : ops) {
        nq += op != 'D';
        nt += op != 'I';
      }
      ok = nq == q.size() && nt == t.size();
    }
    if (!ok) {
      ++failed;
      std::fputs((line + "\n").c_str(), out);  // unchanged
      continue;
    }
    std::uint64_t m0, x0, m1, x1;
    Count(q.c_str(), t.c_str(), ops, m0, x0);
    const std::uint64_t mv = raven::LeftAlignGaps(q.c_str(), t.c_str(), ops);
    Count(q.c_str(), t.c_str(), ops, m1, x1);
    if (m0 != m1 || x0 != x1) {
      std::cerr << "score changed for " << v[0] << " " << v[5] << std::endl;
      return 1;
    }
    match_ok += m0 == std::strtoull(v[9].c_str(), nullptr, 10);
    moved += mv;
    changed += mv > 0;
    total_t += t.size();
    if (trim) {
      std::size_t first = 0, last = 0;
      raven::BestScoringStretch(q.c_str(), t.c_str(), ops, &first, &last);
      if (last > first && (first > 0 || last < ops.size())) {
        // bases of each sequence in the dropped columns, at each end
        std::size_t q0 = 0, t0 = 0, q1 = 0, t1 = 0, qi = 0, ti = 0;
        std::uint64_t mt = 0;
        for (std::size_t c = 0; c < ops.size(); ++c) {
          const char op = ops[c];
          const bool head = c < first, tail = c >= last;
          if (op == 'M' && (head || tail)) {
            mt += q[qi] == t[ti];
          }
          if (op != 'D') {
            if (head) ++q0; else if (tail) ++q1;
          }
          if (op != 'I') {
            if (head) ++t0; else if (tail) ++t1;
          }
          qi += op != 'D';
          ti += op != 'I';
        }
        long qs = std::atol(v[2].c_str()), qe = std::atol(v[3].c_str());
        long ts = std::atol(v[7].c_str()), te = std::atol(v[8].c_str());
        // the aligned query is reverse-complemented for '-': its head is the
        // end of the forward span
        if (v[4] == "-") {
          qs += q1;
          qe -= q0;
        } else {
          qs += q0;
          qe -= q1;
        }
        ts += t0;
        te -= t1;
        std::vector<char> kept(ops.begin() + first, ops.begin() + last);
        std::uint64_t m2, x2;
        Count(q.c_str() + q0, t.c_str() + t0, kept, m2, x2);
        ++trimmed;
        trimmed_t += t0 + t1;
        trimmed_cols += ops.size() - kept.size();
        trimmed_match += mt;
        v[2] = std::to_string(qs);
        v[3] = std::to_string(qe);
        v[7] = std::to_string(ts);
        v[8] = std::to_string(te);
        v[9] = std::to_string(m2);
        v[10] = std::to_string(kept.size());
        ops.swap(kept);
      }
    }
    std::string rec;
    for (int k = 0; k < 12; ++k) {
      rec += v[k];
      rec += '\t';
    }
    rec += "cg:Z:" + raven::CompressCigar(ops) + "\n";
    std::fputs(rec.c_str(), out);
  }
  const int rin = pclose(in), rout = pclose(out);
  std::cout << records << "\t" << changed << "\t" << moved << "\t" << match_ok << "\t" << failed;
  if (trim) {
    std::cout << "\t" << trimmed << "\t" << trimmed_t << "\t" << total_t << "\t" << trimmed_cols
              << "\t" << trimmed_match;
  }
  std::cout << std::endl;
  return rin == 0 && rout == 0 ? 0 : 1;
}
