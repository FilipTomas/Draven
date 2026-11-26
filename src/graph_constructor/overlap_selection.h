#ifndef RAVEN_OVERLAP_SELECTION_H
#define RAVEN_OVERLAP_SELECTION_H

#include <cstdint>
#include <string>
#include <vector>

#include "extended_overlap.h"

// In-process port of the correction-overlap selection from
// Herro_assembly_tools/jupyter_notebooks/mm2_draven_match.ipynb:
//
//   1. per-overlap features (base + derived + per-target ranks)
//   2. random forest trained in sklearn, exported with
//      scripts/export_rf_model.py
//   3. inference -> P(useful overlap)
//   4. per-target windowing: keep the top-K overlaps of every window,
//      final set = union across windows
//
// A "pile" below is extended_overlaps[i] of one target (lhs) read, the unit
// the notebook groups by (tn).

namespace overlap_selection {

// Feature names in model column order (notebook's `feature_cols`).
const std::vector<std::string>& FeatureNames();

// Row-major [pile.size() x FeatureNames().size()] feature matrix, with the
// notebook's fillna(0) applied. query_lengths[k] is the inflated length of
// pile[k].overlap.rhs_id.
std::vector<float> ComputeFeatures(
    const std::vector<extended_overlap>& pile,
    std::uint32_t target_length,
    const std::vector<std::uint32_t>& query_lengths);

class RandomForest {
 public:
  // Throws std::runtime_error on a malformed file or when the feature names
  // stored in the file differ from FeatureNames().
  void Load(const std::string& path);

  // sklearn predict_proba(x)[:, 1]
  double PredictProba(const float* x) const;

  bool empty() const { return trees_.empty(); }
  std::size_t num_trees() const { return trees_.size(); }

  // The file's format version, which is also its feature set, by cost:
  //   1: trained on dumps where the restored features below were all 0;
  //      draven leaves them 0 (it does not compute them)
  //   2: the overhang lengths and the error and repeat fractions (nearly
  //      free); the Jaccards of 3 and 4 stay 0
  //   3: also the diploid Jaccards of the extrapolated ends (costly: the
  //      ends are long)
  //   4: also the found-span Jaccard (a FracMinHash estimate; costly too)
  // The training dump (--dump-overlaps-only) computes all of them.
  int version() const { return version_; }
  bool uses_restored_features() const { return version_ >= 2; }
  bool uses_end_jaccards() const { return version_ >= 3; }
  bool uses_found_span_jaccard() const { return version_ >= 4; }

 private:
  struct Node {
    std::int32_t left;
    std::int32_t right;
    std::int32_t feature;
    double threshold;
    double p_positive;
  };

  std::vector<std::vector<Node>> trees_;
  int version_ = 0;
};

// Notebook's select_window_topk for one target: split [0, target_length)
// into window_size windows, keep the top_k highest-probability overlaps of
// each window. With require_full_window an overlap is eligible only if it
// spans the whole window, otherwise any overlap touching it is.
// With sub_selected (and 0 < sub_k), it also marks the top sub_k of each
// window, a subset of the selected ones (what top_k = sub_k would keep, up
// to ties); the selection itself does not change.
std::vector<bool> SelectWindowTopK(
    const std::vector<extended_overlap>& pile,
    const std::vector<double>& probabilities,
    std::uint32_t target_length,
    std::uint32_t window_size,
    std::uint32_t top_k,
    bool require_full_window,
    std::uint32_t sub_k = 0,
    std::vector<bool>* sub_selected = nullptr);

}  // namespace overlap_selection

#endif  // RAVEN_OVERLAP_SELECTION_H
