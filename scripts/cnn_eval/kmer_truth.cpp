// Ground-truth k-mer classes for the reads of a draven --dump-cnn file, from
// the k-mer copy counts of a diploid assembly (as ClassPro's prof2class: the
// count of a read's k-mer in the genome, 0 error, 1 haploid, 2 diploid,
// more repeat), kept per haplotype.
//
//   kmer_truth <assembly.fasta> <cnn_dump.bin> <out.truth> [threads]
//
// Contigs named *_MATERNAL count for the maternal haplotype, *_PATERNAL for
// the paternal one, any other contig (chrM in hg002v1.1) for the maternal.
// k comes from the dump. Canonical k-mers, k <= 31.
//
// Output (little-endian): 8 B magic "KTRUv1\0\0", u32 k; then per dump read,
// in dump order: u32 name_len, name, u32 n_pos, u8 truth[n_pos], where
// truth = min(maternal copies, 15) << 4 | min(paternal copies, 15).
//
// Build: g++ -O3 -march=native -fopenmp -o kmer_truth kmer_truth.cpp

#include <fcntl.h>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <parallel/algorithm>
#include <string>
#include <vector>

namespace {

constexpr int kIndexBits = 28;  // lookup buckets by the top bits of a k-mer

double Now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

std::uint8_t Code(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
  }
}

struct Contig {
  std::string name;
  std::string seq;
  int hap;  // 0 maternal, 1 paternal
};

std::vector<Contig> ReadFasta(const std::string& path) {
  std::ifstream in(path);
  if (!in) {
    std::cerr << "cannot read " << path << "\n";
    std::exit(1);
  }
  std::vector<Contig> contigs;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    if (line[0] == '>') {
      Contig c;
      c.name = line.substr(1, line.find_first_of(" \t") - 1);
      auto ends_with = [&](const std::string& s) {
        return c.name.size() >= s.size() &&
               c.name.compare(c.name.size() - s.size(), s.size(), s) == 0;
      };
      c.hap = ends_with("_PATERNAL") ? 1 : 0;
      contigs.push_back(std::move(c));
    } else {
      contigs.back().seq += line;
    }
  }
  return contigs;
}

// Calls f(position, canonical k-mer) for every k-mer without a non-ACGT base.
template <typename F>
void ForEachKmer(const char* s, std::size_t n, int k, F&& f) {
  const std::uint64_t mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
  const int shift = 2 * (k - 1);
  std::uint64_t fwd = 0, rev = 0;
  int valid = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const std::uint8_t c = Code(s[i]);
    if (c > 3) {
      valid = 0;
      fwd = rev = 0;
      continue;
    }
    fwd = ((fwd << 2) | c) & mask;
    rev = (rev >> 2) | (static_cast<std::uint64_t>(3 - c) << shift);
    if (++valid >= k) {
      f(i + 1 - k, std::min(fwd, rev));
    }
  }
}

struct Table {
  int k = 0;
  std::vector<std::uint64_t> keys;  // sorted distinct canonical k-mers
  std::vector<std::uint8_t> copies; // maternal << 4 | paternal, each <= 15
  std::vector<std::uint64_t> index; // bucket b: keys[index[b], index[b + 1])
  int index_shift = 0;

  std::uint8_t Lookup(std::uint64_t kmer) const {
    const std::uint64_t b = kmer >> index_shift;
    auto first = keys.begin() + index[b];
    auto last = keys.begin() + index[b + 1];
    auto it = std::lower_bound(first, last, kmer);
    if (it == last || *it != kmer) return 0;
    return copies[it - keys.begin()];
  }
};

Table BuildTable(const std::vector<Contig>& contigs, int k) {
  double t = Now();
  // one slot per k-mer position, tagged with the haplotype in the low bit;
  // positions with a non-ACGT base stay at the sentinel (sorted last)
  std::vector<std::size_t> offset(contigs.size() + 1, 0);
  for (std::size_t c = 0; c < contigs.size(); ++c) {
    const std::size_t n = contigs[c].seq.size();
    offset[c + 1] = offset[c] + (n >= static_cast<std::size_t>(k) ? n - k + 1 : 0);
  }
  std::vector<std::uint64_t> entries(offset.back());
  const std::uint64_t kSentinel = ~0ULL;
#pragma omp parallel for schedule(dynamic, 1)
  for (std::size_t c = 0; c < contigs.size(); ++c) {
    std::uint64_t* out = entries.data() + offset[c];
    std::fill(out, out + (offset[c + 1] - offset[c]), kSentinel);
    const std::uint64_t hap = contigs[c].hap;
    ForEachKmer(contigs[c].seq.data(), contigs[c].seq.size(), k,
                [&](std::size_t p, std::uint64_t kmer) { out[p] = (kmer << 1) | hap; });
  }
  std::cerr << "[kmer_truth] " << entries.size() << " assembly k-mer positions "
            << (Now() - t) << " s\n";

  t = Now();
  __gnu_parallel::sort(entries.begin(), entries.end());
  std::cerr << "[kmer_truth] sorted " << (Now() - t) << " s\n";

  t = Now();
  Table table;
  table.k = k;
  std::vector<std::uint8_t> copies;
  copies.reserve(entries.size() / 2);
  std::size_t out = 0;
  for (std::size_t i = 0; i < entries.size() && entries[i] != kSentinel;) {
    const std::uint64_t kmer = entries[i] >> 1;
    std::uint32_t mat = 0, pat = 0;
    while (i < entries.size() && entries[i] != kSentinel && (entries[i] >> 1) == kmer) {
      (entries[i] & 1) ? ++pat : ++mat;
      ++i;
    }
    entries[out++] = kmer;  // compacted in place: out <= i
    copies.push_back(static_cast<std::uint8_t>(std::min(mat, 15u) << 4 | std::min(pat, 15u)));
  }
  entries.resize(out);
  entries.shrink_to_fit();
  table.keys = std::move(entries);
  table.copies = std::move(copies);

  const int bits = std::min(kIndexBits, 2 * k);
  table.index_shift = 2 * k - bits;
  table.index.assign((1ULL << bits) + 1, 0);
  for (std::uint64_t key : table.keys) ++table.index[(key >> table.index_shift) + 1];
  for (std::size_t b = 1; b < table.index.size(); ++b) table.index[b] += table.index[b - 1];
  std::cerr << "[kmer_truth] " << table.keys.size() << " distinct k-mers "
            << (Now() - t) << " s\n";
  return table;
}

struct DumpRead {
  const char* name;
  std::uint32_t name_len;
  const char* seq;
  std::uint32_t read_len;
  std::uint32_t n_pos;
};

}  // namespace

int main(int argc, char** argv) {
  if (argc < 4) {
    std::cerr << "usage: kmer_truth <assembly.fasta> <cnn_dump.bin> <out.truth> [threads]\n";
    return 1;
  }
  if (argc > 4) omp_set_num_threads(std::atoi(argv[4]));

  // the dump: header, then index its records
  const int fd = open(argv[2], O_RDONLY);
  struct stat st;
  if (fd < 0 || fstat(fd, &st) != 0) {
    std::cerr << "cannot read " << argv[2] << "\n";
    return 1;
  }
  const std::size_t size = st.st_size;
  const char* buf = static_cast<const char*>(mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0));
  if (buf == MAP_FAILED || size < 24 || std::memcmp(buf, "DCNNv1", 6) != 0) {
    std::cerr << argv[2] << ": not a --dump-cnn file\n";
    return 1;
  }
  auto u32 = [&](std::size_t off) {
    std::uint32_t v;
    std::memcpy(&v, buf + off, 4);
    return v;
  };
  const int k = static_cast<int>(u32(8));
  if (k < 1 || k > 31) {
    std::cerr << "k = " << k << " not supported\n";
    return 1;
  }
  std::vector<DumpRead> reads;
  for (std::size_t off = 24; off < size;) {
    DumpRead r;
    r.name_len = u32(off); off += 4;
    r.name = buf + off; off += r.name_len;
    r.read_len = u32(off); off += 4;
    r.seq = buf + off; off += r.read_len;
    r.n_pos = u32(off); off += 4;
    off += 4ULL * r.n_pos;           // u16 count, u8 avg_q, u8 min_q
    const std::uint32_t n_win = u32(off); off += 4 + n_win + 1;
    reads.push_back(r);
  }
  std::cerr << "[kmer_truth] " << reads.size() << " reads in the dump, k = " << k << "\n";

  double t = Now();
  const Table table = BuildTable(ReadFasta(argv[1]), k);
  std::cerr << "[kmer_truth] table built " << (Now() - t) << " s\n";

  t = Now();
  std::vector<std::vector<std::uint8_t>> truth(reads.size());
  std::uint64_t mismatched = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : mismatched)
  for (std::size_t r = 0; r < reads.size(); ++r) {
    std::vector<std::uint8_t>& out = truth[r];
    out.assign(reads[r].n_pos, 0);
    std::size_t seen = 0;
    ForEachKmer(reads[r].seq, reads[r].read_len, k, [&](std::size_t p, std::uint64_t kmer) {
      if (p < out.size()) out[p] = table.Lookup(kmer);
      ++seen;
    });
    mismatched += seen != reads[r].n_pos;  // the dump has every position
  }
  std::cerr << "[kmer_truth] looked up " << (Now() - t) << " s; reads whose k-mer "
            << "count differs from the dump: " << mismatched << "\n";

  std::FILE* out = std::fopen(argv[3], "wb");
  if (out == nullptr) {
    std::cerr << "cannot write " << argv[3] << "\n";
    return 1;
  }
  const char magic[8] = {'K', 'T', 'R', 'U', 'v', '1', 0, 0};
  const std::uint32_t k32 = k;
  std::fwrite(magic, 1, 8, out);
  std::fwrite(&k32, 4, 1, out);
  for (std::size_t r = 0; r < reads.size(); ++r) {
    std::fwrite(&reads[r].name_len, 4, 1, out);
    std::fwrite(reads[r].name, 1, reads[r].name_len, out);
    std::fwrite(&reads[r].n_pos, 4, 1, out);
    std::fwrite(truth[r].data(), 1, truth[r].size(), out);
  }
  if (std::fclose(out) != 0) {
    std::cerr << "cannot write " << argv[3] << "\n";
    return 1;
  }
  std::cerr << "[kmer_truth] wrote " << argv[3] << "\n";
  return mismatched == 0 ? 0 : 2;
}
