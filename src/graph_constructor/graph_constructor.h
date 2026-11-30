
#ifndef RAVEN_GRAPH_CONSTRUCTOR_H
#define RAVEN_GRAPH_CONSTRUCTOR_H

#include <functional>
#include <fstream>
#include <memory>
#include <string>
#include "biosoup/nucleic_acid.hpp"
#include "pile.hpp"
#include "option_manager.h"
#include "biosoup/timer.hpp"
#include "ram/kmer_counter.hpp"
#include <initializer_list>
#include "correction_candidate.h"
#include "candidate_spill.h"
#include "quality_spill.h"
#include <numeric>

namespace ram {
class MinimizerEngine;
}

namespace overlap_selection {
class RandomForest;
}  // namespace overlap_selection

namespace raven {

class Graph_Constructor {
public:
  Graph_Constructor() = default;

  Graph_Constructor(Graph &graph,
                    std::shared_ptr<thread_pool::ThreadPool> thread_pool = nullptr);

  // break chimeric sequences, remove contained sequences and overlaps not
  // spanning bridged repeats at sequence ends
  void Construct(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,  // NOLINT
    Program_Parameters &param);

  // Stream reads from `sequence_path` while counting their k-mers in-process,
  // so parsing (single-threaded I/O) overlaps counting (pool). Fills
  // `sequences` and populates the internal counter that Construct then reuses
  // (used on the --internal-count path instead of a separate Parse + count).
  void LoadAndCount(
    const std::string &sequence_path,
    Program_Parameters &param,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences);
  
  // Writes correction.paf (or the --dump-* debug output) and ends the process
  // with exit status 0 without running destructors.
  [[noreturn]] void ConstructCorrectionOverlaps(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,  // NOLINT
    Program_Parameters &param);

  void LoadFromGfa(const std::string &gfa_path);
  void LoadFromPaf(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences, const std::string &paf_path);
private:
  void ConstructOverlaps(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                         std::vector<std::vector<extended_overlap>> &extended_overlaps,
                         biosoup::Timer &timer,
                         Program_Parameters &param);
  void ConstructOverlapsForCorrection(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                         std::vector<std::vector<extended_overlap>> &extended_overlaps,
                         biosoup::Timer &timer,
                         Program_Parameters &param);
                         
  void AlignBackboneReads(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                         std::vector<std::vector<extended_overlap>> &extended_overlaps,
                         biosoup::Timer &timer,
                         Program_Parameters &param);

  void ConstructOverlapsFromGT(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                               std::vector<std::vector<extended_overlap>> &extended_overlaps,
                               biosoup::Timer &timer,
                               Program_Parameters &param);
  void ConstructOverlapGraph(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                              std::vector<std::vector<extended_overlap>> &overlaps,
                              biosoup::Timer &timer,
                              Program_Parameters &param);
                              
  void ConstructAssemblyGraph(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                              std::vector<std::vector<extended_overlap>> &overlaps,
                              biosoup::Timer &timer,
                              Program_Parameters &param);

  void ConstructOnlyBackboneGraph(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>& sequences,
    std::vector<std::vector<extended_overlap>>& overlaps,
    biosoup::Timer& timer,
    Program_Parameters& param);
                        
  void ConstructBackboneGraph(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>& sequences,
    std::vector<std::vector<extended_overlap>>& overlaps,
    biosoup::Timer& timer,
    Program_Parameters& param);
  
  void ConstructAssemblyGraphInPhases(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                                               std::vector<std::vector<extended_overlap>> &overlaps,
                                               biosoup::Timer &timer,
                                               Program_Parameters &param);

  void LoadOverlapsFromPaf(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                           std::vector<std::vector<extended_overlap>> &extended_overlaps,
                           bool load_cigar,
                           Program_Parameters &param);

  // pile_aligned(i), if set, runs on the worker thread as soon as pile i
  // is aligned (e.g. to write it out and free it).
  void LoadOverlapsAndAlign(Program_Parameters &param, std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences, std::vector<std::vector<extended_overlap>> &extended_overlaps,
                            const std::function<void(std::uint32_t)> &pile_aligned = nullptr);
  // Aligns the piles [first, last) (all by default).
  void AlignCorrectionOverlaps(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                               std::vector<std::vector<extended_overlap>> &extended_overlaps,
                               std::uint32_t kmer_len,
                               double max_edit_rate,
                               std::uint32_t seed_spacing,
                               bool early_reject,
                               const std::function<void(std::uint32_t)> &pile_aligned = nullptr,
                               std::uint32_t first = 0,
                               std::uint32_t last = static_cast<std::uint32_t>(-1));
  // Reads group `group` of the spilled candidates into correction_candidates_
  // (only the piles of reads that will be corrected).
  void LoadCandidateGroup(std::uint32_t group);
  // Whether read i is corrected: a backbone read, not strongly contained, and
  // listed in --target-reads if that was given.
  bool IsCorrected(std::uint32_t i) const;
  // Reads --target-reads into target_mask_ (exits if no name matches).
  void LoadTargetReads(const std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                       const std::string &path);
  // Logs how many reads (and bases) are corrected, strongly contained, or
  // left out with only weak candidates, and lists the latter in
  // untargeted_reads.tsv.
  void LogCorrectionTargets(const std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences);
  // Logs the heap bytes (by capacity) of the large structures next to the
  // resident size, to see what makes up a memory peak. counters: k-mer
  // counters alive at that point (null entries are skipped); unique_kmer_bits:
  // bytes of the per-read unique k-mer bits.
  void LogMemoryBreakdown(const char *stage,
                          const std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                          const ram::MinimizerEngine &engine,
                          std::initializer_list<const ram::KmerCounter *> counters,
                          std::uint64_t unique_kmer_bits) const;
  // Totals of SelectCorrectionOverlaps over the groups of piles it runs on.
  struct SelectionStats {
    std::uint64_t candidates = 0;
    std::uint64_t kept = 0;
    std::uint64_t skipped = 0;  // invalid coordinates
    // kept overlaps whose support read is strongly contained: in the
    // target, or overlapping it otherwise (dovetail, or containing it)
    std::uint64_t kept_contained_support = 0;
    std::uint64_t kept_dovetail_contained_support = 0;
  };
  // Selects among the candidates of the piles [first, last) and frees them.
  void SelectCorrectionOverlaps(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                                std::vector<std::vector<extended_overlap>> &extended_overlaps,
                                Program_Parameters &param,
                                const overlap_selection::RandomForest &forest,
                                std::uint32_t first, std::uint32_t last,
                                SelectionStats &stats);
  void MapSequences(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                    std::vector<std::vector<extended_overlap>> &extended_overlaps,
                    biosoup::Timer &timer,
                    Program_Parameters &param);

  void MapSequencesFast(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                        std::vector<std::vector<extended_overlap>> &extended_overlaps,
                        biosoup::Timer &timer,
                        Program_Parameters &param);
                        
  void TrimAndAnnotatePiles(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                            std::vector<std::vector<extended_overlap>> &extended_overlaps,
                            biosoup::Timer &timer,
                            Program_Parameters &param);
  void ResolveSnps(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                   std::vector<std::vector<extended_overlap>> &extended_overlaps,
                   biosoup::Timer &timer,
                   Program_Parameters &param);
  void ResolveOverlapType(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                           std::vector<std::vector<extended_overlap>> &extended_overlaps,
                           biosoup::Timer &timer,
                           Program_Parameters &param);
void ResolveContainedReads(std::vector<std::unique_ptr<biosoup::NucleicAcid>>& sequences,
                            std::vector<std::vector<extended_overlap>>& extended_overlaps,
                            biosoup::Timer& timer,
                            std::uint32_t containment_threshold);
  // PASS 1 of ResolveContainedReads for one overlap copy (overlap type,
  // containment votes, backbone marks); returns the read that got a vote, or
  // -1. Candidate: extended_overlap or correction_candidate.
  template <typename Candidate>
  std::uint32_t ApplyContainmentPass1(
      Candidate& ext_ovlp,
      const std::vector<std::unique_ptr<biosoup::NucleicAcid>>& sequences,
      std::uint32_t* containment_votes);
  // Correction mapping: apply PASS 1 to a copy as it is stored in
  // correction_candidates_, keeping nothing in the piles of reads that have
  // reached the containment threshold.
  void StoreCorrectionCandidate(
      correction_candidate&& candidate,
      const std::vector<std::unique_ptr<biosoup::NucleicAcid>>& sequences);
  // Correction path: what ResolveContainedReads does after PASS 1, which ran
  // as mapping stored the candidates (its PASS 2 categories go unused here).
  void ResolveContainedCandidates(biosoup::Timer& timer);
  void ResolveContainedReadsGT(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                              std::vector<std::vector<extended_overlap>> &extended_overlaps,
                              biosoup::Timer &timer);
  void ResolveChimericSequences(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                                std::vector<std::vector<extended_overlap>> &extended_overlaps,
                                biosoup::Timer &timer);

  void PrintPiles(const std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences);

  void LoadHerroSNPs(const std::string &herro_snps_path,
                     std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences);
  void LoadAnnotations(std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                       std::vector<std::vector<extended_overlap>> &extended_overlaps,
                       Program_Parameters &param);
  void LoadOverlaps(const std::string &overlaps_path,
                    std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                    std::vector<std::vector<extended_overlap>> &extended_overlaps,
                    bool load_cigar);
  void LoadGTOverlaps(const std::string &overlaps_path,
                    std::vector<std::unique_ptr<biosoup::NucleicAcid>> &sequences,
                    std::vector<std::vector<extended_overlap>> &extended_overlaps,
                    bool load_cigar);
  
  void FindHistogramPeaks();

  Graph &graph_;
  std::shared_ptr<thread_pool::ThreadPool> thread_pool_;
  // Populated by LoadAndCount (overlapped load+count); reused by MapSequencesFast.
  std::unique_ptr<ram::KmerCounter> internal_counter_;
  // LoadAndCount: totals over every counted read (with --keep-reads, also
  // the reads it dropped), for estimates from the counter's k-mer counts
  std::uint64_t counted_reads_ = 0;
  std::uint64_t counted_bases_ = 0;
  std::uint64_t counted_kmer_instances_ = 0;
  // Correction path: containment votes applied while mapping stores overlaps
  // (empty when not tracking), and the threshold for strong containment.
  std::vector<std::uint32_t> containment_votes_;
  std::uint32_t containment_threshold_ = 3;
  // --nohap-containment (0: off), see NohapContainmentVote
  float nohap_containment_ = 0.f;
  // An overlap with no haploid signal in a read, not between two HOR reads,
  // with diploid Jaccard over --nohap-containment: votes as a strong one
  template <typename Candidate>
  bool NohapContainmentVote(const Candidate& o) const {
    // the complement of has_hap_signal where the label is set
    return nohap_containment_ > 0.f && !(o.q_hor && o.t_hor) &&
           !(o.lhs_hap > 0.0005 && o.rhs_hap > 0.0005) &&
           o.diploid_jaccard_full_overlap > nohap_containment_;
  }
  // --left-align-gaps, --trim-alignment-ends (AlignCorrectionOverlaps)
  bool left_align_gaps_ = false;
  bool trim_alignment_ends_ = false;
  // --nohap-max-multicopy (< 0: off)
  float nohap_max_multicopy_ = -1.f;
  // Whether a NohapContainmentVote overlap of this type (overlap_type_extended:
  // 1 lhs contained, 2 rhs contained) may vote: its contained read's
  // multi-copy fraction is at most --nohap-max-multicopy (other types, or
  // the option off: always)
  bool NohapMulticopyOk(std::uint32_t type, std::uint32_t lhs_id,
                        std::uint32_t rhs_id) const;
  // Correction path: candidate overlaps per read, from mapping to selection
  std::vector<std::vector<correction_candidate>> correction_candidates_;
  // With --spill-dir, mapping writes the candidates here instead, and
  // selection reads them back one group of piles at a time.
  std::unique_ptr<CandidateSpill> candidate_spill_;
  // With --spill-dir, LoadAndCount writes the qualities here and sketching
  // reads each read's back.
  std::unique_ptr<QualitySpill> quality_spill_;
  // With --target-reads, the reads to correct (empty: every target read);
  // mapping keeps no candidates in other piles.
  std::vector<bool> target_mask_;
  // Correction path: reads that got at least one candidate pile entry, for
  // the log of which reads are corrected and which are not.
  std::vector<bool> has_candidate_;
  // --dump-candidates: one line per candidate overlap as mapping stores it
  std::unique_ptr<std::ofstream> candidate_dump_;
  std::string candidate_dump_prefix_;
  // Compute the overhang lengths, error and repeat fractions and found-span
  // and overhang Jaccards of every candidate (for a DRAVEN_RF 2 model and
  // for the training dump; a DRAVEN_RF 1 model was trained with them 0).
  bool compute_restored_features_ = false;
  // ... the diploid Jaccards of the extrapolated ends (DRAVEN_RF 3, dump)
  bool compute_end_jaccards_ = false;
  // ... and the found-span Jaccard (DRAVEN_RF 4, dump)
  bool compute_found_span_jaccard_ = false;

  double disagreement_;
};

} // raven

#endif //RAVEN_GRAPH_CONSTRUCTOR_H
