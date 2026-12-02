
#include <getopt.h>
#include <iostream>
#include <filesystem>
#include "option_manager.h"

#include <algorithm>

enum program_opt {
  // above every char, so no value equals a short option's
  opt_error_corrected_reads = 256,
  opt_herro_snps,
  opt_split,
  opt_graphical_fragment_assembly,
  opt_resume,
  opt_disable_checkpoints,
  opt_version,
  opt_help,
  opt_output,
  opt_input_gfa,
  opt_input_paf,
  opt_paf,
  opt_load_paf,
  opt_load_gt_overlaps,
  opt_print_gfa_seq,
  opt_correction_overlaps,

  opt_kmer_len,
  opt_window_len,
  opt_frequency,
  opt_hpc,
  opt_bandwidth,
  opt_chain_n,
  opt_match_n,
  opt_gap_size,
  opt_fraction,
  opt_coverage,
  opt_hor_count,
  opt_hor_percent,
  opt_nohap_containment,
  opt_nohap_max_multicopy,
  opt_left_align_gaps,
  opt_trim_alignment_ends,
  opt_index_parts,
  opt_minimizers,
  opt_no_fuse,
  opt_internal_count,
  opt_bloom_gb,
  opt_store_kmer_ids,
  opt_merge_fragments,
  opt_infix_align,
  opt_dump_overlaps_only,
  opt_dump_all_overlaps,
  opt_rf_model,
  opt_rf_window_size,
  opt_rf_top_k,
  opt_rf_any_overlap,
  opt_dump_rf_scores,
  opt_rf_sub_top_k,
  opt_target_reads,
  opt_keep_reads,
  opt_dump_cnn,
  opt_stop_after_sketch,
  opt_dump_candidates,
  opt_stop_after_containment,
  opt_cnn_classes,
  opt_anchor_spacing,
  opt_seed_spacing,
  opt_max_edit_rate,
  opt_early_reject,
  opt_two_pass_index_above,
  opt_spill_dir,
  opt_spill_groups,
  opt_fastk_counts,
  opt_threads,

  opt_max_overlaps,
  opt_disagreement,
  opt_valid_region_length,
  opt_valid_region_coverage,
  opt_cleaning_rounds,
  opt_min_unitig_size,
  opt_ploidy,

  opt_ultralong_phasing,
  opt_polishing_rounds
};

static struct option options[] = {
    {"error-corrected-reads", required_argument, nullptr, opt_error_corrected_reads},
    {"herro-snps", required_argument, nullptr, opt_herro_snps},
    {"split", required_argument, nullptr, opt_split},
    {"graphical-fragment-assembly", required_argument, nullptr, opt_graphical_fragment_assembly},
    {"resume", no_argument, nullptr, opt_resume},
    {"disable-checkpoints", no_argument, nullptr, opt_disable_checkpoints},
    {"version", no_argument, nullptr, opt_version},
    {"help", no_argument, nullptr, opt_help},
    {"output", required_argument, nullptr, opt_output},
    {"input-gfa", required_argument, nullptr, opt_input_gfa},
    {"input-paf", required_argument, nullptr, opt_input_paf},
    {"paf", no_argument, nullptr, opt_paf},
    {"load-paf", required_argument, nullptr, opt_load_paf},
    {"load-gt-overlaps", required_argument, nullptr, opt_load_gt_overlaps},
    {"print-seq", no_argument, nullptr, opt_print_gfa_seq},
    {"correction-overlaps", no_argument, nullptr, opt_correction_overlaps},

    {"kmer-len", required_argument, nullptr, opt_kmer_len},
    {"window-len", required_argument, nullptr, opt_window_len},
    {"frequency", required_argument, nullptr, opt_frequency},
    {"hpc", no_argument, nullptr, opt_hpc},
    {"bandwidth", required_argument, nullptr, opt_bandwidth},
    {"chain_n", required_argument, nullptr, opt_chain_n},
    {"match_n", required_argument, nullptr, opt_match_n},
    {"gap_size", required_argument, nullptr, opt_gap_size},
    {"fraction", required_argument, nullptr, opt_fraction},
    {"coverage", required_argument, nullptr, opt_coverage},
    {"hor-count", required_argument, nullptr, opt_hor_count},
    {"hor-percent", required_argument, nullptr, opt_hor_percent},
    {"nohap-containment", required_argument, nullptr, opt_nohap_containment},
    {"nohap-max-multicopy", required_argument, nullptr, opt_nohap_max_multicopy},
    {"left-align-gaps", no_argument, nullptr, opt_left_align_gaps},
    {"trim-alignment-ends", no_argument, nullptr, opt_trim_alignment_ends},
    {"minimizers", no_argument, nullptr, opt_minimizers},
    {"no-fuse", no_argument, nullptr, opt_no_fuse},
    {"internal-count", no_argument, nullptr, opt_internal_count},
    {"bloom-gb", required_argument, nullptr, opt_bloom_gb},
    {"store-kmer-ids", no_argument, nullptr, opt_store_kmer_ids},
    {"merge-fragments", no_argument, nullptr, opt_merge_fragments},
    {"infix-align", no_argument, nullptr, opt_infix_align},
    {"dump-overlaps-only", no_argument, nullptr, opt_dump_overlaps_only},
    {"dump-all-overlaps", no_argument, nullptr, opt_dump_all_overlaps},
    {"rf-model", required_argument, nullptr, opt_rf_model},
    {"rf-window-size", required_argument, nullptr, opt_rf_window_size},
    {"rf-top-k", required_argument, nullptr, opt_rf_top_k},
    {"rf-any-overlap", no_argument, nullptr, opt_rf_any_overlap},
    {"dump-rf-scores", no_argument, nullptr, opt_dump_rf_scores},
    {"rf-sub-top-k", required_argument, nullptr, opt_rf_sub_top_k},
    {"target-reads", required_argument, nullptr, opt_target_reads},
    {"keep-reads", required_argument, nullptr, opt_keep_reads},
    {"dump-cnn", required_argument, nullptr, opt_dump_cnn},
    {"stop-after-sketch", no_argument, nullptr, opt_stop_after_sketch},
    {"dump-candidates", required_argument, nullptr, opt_dump_candidates},
    {"stop-after-containment", no_argument, nullptr, opt_stop_after_containment},
    {"cnn-classes", required_argument, nullptr, opt_cnn_classes},
    {"anchor-spacing", required_argument, nullptr, opt_anchor_spacing},
    {"seed-spacing", required_argument, nullptr, opt_seed_spacing},
    {"max-edit-rate", required_argument, nullptr, opt_max_edit_rate},
    {"early-reject", required_argument, nullptr, opt_early_reject},
    {"two-pass-index-above", required_argument, nullptr, opt_two_pass_index_above},
    {"index-parts", required_argument, nullptr, opt_index_parts},
    {"spill-dir", required_argument, nullptr, opt_spill_dir},
    {"spill-groups", required_argument, nullptr, opt_spill_groups},
    {"fastk-counts", required_argument, nullptr, opt_fastk_counts},
    {"threads", required_argument, nullptr, opt_threads},

    {"max-overlaps", required_argument, nullptr, opt_max_overlaps},
    {"disagreement", required_argument, nullptr, opt_disagreement},
    {"valid-region-length", required_argument, nullptr, opt_valid_region_length},
    {"valid-region-coverage", required_argument, nullptr, opt_valid_region_coverage},
    {"cleaning-rounds", required_argument, nullptr, opt_cleaning_rounds},
    {"min-unitig-size", required_argument, nullptr, opt_min_unitig_size},
    {"ploidy", required_argument, nullptr, opt_ploidy},

    {"ultralong-phasing", required_argument, nullptr, opt_ultralong_phasing},
    {"polishing-rounds", required_argument, nullptr, opt_polishing_rounds},

    {nullptr, 0, nullptr, 0}
};

std::string optstr = "K:W:F:HB:C:M:G:t:X:D:R:";

void Help() {
  std::cout <<
            "Usage: raven [options ...] <sequences>\n"
            "\n"
            "  # default output is to stdout in FASTA format\n"
            "  <sequences>\n"
            "    input file in FASTA/FASTQ format (can be compressed with gzip)\n"
            "\n"
            "Options:\n"
            "  Input/Output:\n"
            "    --error-corrected-reads <string>\n"
            "      default: \"\"\n"
            "      path to error corrected reads\n"
            "    --herro-snps <string>\n"
            "      default: \"\"\n"
            "      path to herro snps\n"
            "    --split <int>\n"
            "      default: 0\n"
            "      graph coloring\n"
            "    --graphical-fragment-assembly <string>\n"
            "      prints the assembly graph in GFA format\n"
            "    --resume\n"
            "      resume previous run from last checkpoint\n"
            "    --disable-checkpoints\n"
            "      disable checkpoint file creation\n"
            "    --version\n"
            "      prints the version number\n"
            "    --help\n"
            "      prints this help text\n"
            "    --output <string>\n"
            "      output file name, if it is not set output is written to stdout\n"
            "      for diploid assembly, outputs will be written in 2 files with suffixes -1, -2\n"
            "    --input-gfa <string>\n"
            "      input GFA file name, if it is set raven will skip construction phase\n"
            "    --input-paf <string>\n"
            "      input PAF file name, if it is set raven will load overlaps from PAF file\n"
            "    --paf\n"
            "      overlaps are stored to files in PAF format\n"
            "    --load-paf <string>\n"
            "      load overlaps from PAF files\n"
            "    --print-seq\n"
            "      print sequences in GFA file\n"
            "\n"
            "  Overlap:\n"
            "    -K, --kmer-len <int>\n"
            "      default: 51\n"
            "      length of minimizers used to find overlaps\n"
            "    -W, --window-len <int>\n"
            "      default: 30\n"
            "      length of sliding window from which minimizers are sampled\n"
            "    -F, --frequency <double>\n"
            "      default: 0.001\n"
            "      threshold for ignoring most frequent minimizers\n"
            "    -H, --hpc\n"
            "     default: false\n"
            "     use HPC overlaps\n"
            "    -B, --bandwidth <int>\n"
            "      default: 500\n"
            "      bandwidth\n"
            "    -C, --chain_n <int>\n"
            "      default: 4\n"
            "      chain_n\n"
            "    -M, --match_n <int>\n"
            "      default: 100\n"
            "      match_n\n"
            "    -G, --gap_size <int>\n"
            "      default: 10000\n"
            "      gap_size\n"
            "    --fraction <double>\n"
            "      default: 0.2\n"
            "      fraction of sequences to use for kmer counting\n"
            "    --coverage <int>\n"
            "      default: 50\n"
            "      diploid sequencing coverage (both haplotypes). Given\n"
            "      explicitly, it also sets the CNN's coverage inputs (diploid\n"
            "      this, haploid half of it); otherwise those are estimated from\n"
            "      the k-mer counts (diploid k-mer peak / fraction of the reads'\n"
            "      k-mer instances that are solid)\n"
            "    --hor-count <float>\n"
            "      default: 0\n"
            "      count over which a k-mer counts toward the HOR flag; 0: 1150x\n"
            "      the diploid k-mer peak (30000 without k-mer counts)\n"
            "    --hor-percent <float>\n"
            "      default: 30\n"
            "      a read is a HOR (satellite) read if at least this percent of\n"
            "      its solid k-mers (counts past the error trough) are over the\n"
            "      HOR count\n"
            "    --nohap-containment <float>\n"
            "      default: 0 (off)\n"
            "      a containment overlap with no haploid signal in one of its\n"
            "      reads (and not between two HOR reads) votes for containment\n"
            "      like a strong one if its diploid Jaccard is over this; the\n"
            "      overlap keeps its label\n"
            "    --nohap-max-multicopy <float>\n"
            "      default: off\n"
            "      with --nohap-containment, such an overlap votes for containing\n"
            "      a read only if at most this fraction of the read's solid k-mers\n"
            "      are multi-copy (counts 1.5-10x the diploid k-mer peak), so reads\n"
            "      from segmental duplications are not contained by a paralog\n"
            "    --left-align-gaps\n"
            "      default: false\n"
            "      move each indel of a correction alignment to its leftmost\n"
            "      equal-score position (minimap2's convention, which HERRO\n"
            "      was trained on); the score is unchanged\n"
            "    --trim-alignment-ends\n"
            "      default: false\n"
            "      keep each correction alignment's best-scoring stretch under\n"
            "      minimap2's ONT scores (2, 4, 4, 2), dropping the low-identity\n"
            "      ends that aligning to the read ends includes\n"
            "    --no-fuse\n"
            "      default: false\n"
            "      use the un-fused 3-pass FastK path (sketch, index, map done\n"
            "      separately) instead of the fused single-pass path; FastK counts\n"
            "      are still loaded (for apples-to-apples benchmarking)\n"
            "    --internal-count\n"
            "      default: false\n"
            "      count k-mers in-process instead of loading a precomputed FastK\n"
            "      table (singletons are dropped); k-mer counts come from the\n"
            "      internal counter\n"
            "    --bloom-gb <double>\n"
            "      default: -1 (auto: size by k-mer instances)\n"
            "      internal-counter bloom size in GB; 0 disables the bloom (exact\n"
            "      count + prune, no false positives, uses more memory)\n"
            "    --store-kmer-ids\n"
            "      default: false\n"
            "      store per-position k-mer ids on each pile (faster Jaccard, more\n"
            "      memory) instead of recomputing them on demand\n"
            "    --merge-fragments\n"
            "      default: false\n"
            "      merge collinear overlap fragments per read pair (span the\n"
            "      outermost anchors) instead of keeping only the longest fragment\n"
            "      and extrapolating it -- more accurate coordinates for error-rich\n"
            "      reads\n"
            "    --infix-align\n"
            "      default: false\n"
            "      align correction overlaps with edlib infix (HW) on a padded\n"
            "      target window and recover exact target coordinates from the\n"
            "      alignment, instead of global (NW) on fixed seed coordinates\n"
            "    --dump-overlaps-only\n"
            "      default: false\n"
            "      dump pre-alignment backbone correction overlaps with features\n"
            "      and stop, skipping the alignment step (debugging); computes\n"
            "      every feature, also those only DRAVEN_RF 2-4 models use\n"
            "    --dump-all-overlaps\n"
            "      default: false\n"
            "      dump EVERY raw ram overlap fragment (no dedup/merge/features/\n"
            "      alignment) to all_overlaps.paf and stop -- for comparing raw\n"
            "      ram coordinates against minimap2 (debugging)\n"
            "    --rf-model <string>\n"
            "      random forest exported with scripts/export_rf_model.py; compute,\n"
            "      score and select correction overlaps in-process (top-K per\n"
            "      target window) instead of loading a selected PAF\n"
            "    --rf-window-size <int>\n"
            "      default: 4096\n"
            "      target window size for --rf-model selection\n"
            "    --rf-top-k <int>\n"
            "      default: 30\n"
            "      overlaps kept per target window for --rf-model selection\n"
            "    --rf-any-overlap\n"
            "      default: false\n"
            "      any overlap touching a window is eligible, instead of only\n"
            "      those spanning the whole window\n"
            "    --dump-rf-scores\n"
            "      default: false\n"
            "      write every candidate's probability and selection to\n"
            "      rf_selection.tsv\n"
            "    --rf-sub-top-k <int>\n"
            "      default: 0\n"
            "      also write the overlaps among the top <int> of a window (a\n"
            "      subset of the --rf-top-k ones, aligned once) to\n"
            "      correction.top<int>.paf\n"
            "    --target-reads <string>\n"
            "      file of read names, one per line: correct only these reads\n"
            "      (select, align and write only their overlaps); mapping,\n"
            "      containment and backbone marks still use every read\n"
            "    --keep-reads <string>\n"
            "      file of read names, one per line: count k-mers over every\n"
            "      read, then keep only these reads (the CNN still sees the\n"
            "      whole dataset's k-mer counts)\n"
            "    --dump-cnn <string>\n"
            "      write each read's CNN inputs and classes to this file\n"
            "    --stop-after-sketch\n"
            "      stop after sketching (k-mer counts and CNN classes)\n"
            "    --dump-candidates <string>\n"
            "      write every candidate overlap (label, containment type) to\n"
            "      <string>.candidates.tsv and each read's status to\n"
            "      <string>.reads.tsv\n"
            "    --stop-after-containment\n"
            "      stop once contained reads are resolved\n"
            "    --cnn-classes <string>\n"
            "      window classes per read to use instead of the CNN's\n"
            "      (e.g. truth classes for an oracle run)\n"
            "    --anchor-spacing <int>\n"
            "      default: 500\n"
            "      align correction overlaps piecewise between minimizer anchors\n"
            "      kept about this many bp apart; 0 aligns each overlap globally\n"
            "      in one piece\n"
            "    --seed-spacing <int>\n"
            "      default: 500\n"
            "      where minimizer anchors are at least twice this far apart (e.g.\n"
            "      the overlap ends) add exact 15-mer match anchors about this many\n"
            "      bp apart; 0 adds none\n"
            "    --max-edit-rate <float>\n"
            "      default: 0.3\n"
            "      reject a correction overlap once its edit distance exceeds this\n"
            "      fraction of its length; 0 aligns every overlap in full\n"
            "    --early-reject <int>\n"
            "      default: 1\n"
            "      with --max-edit-rate, reject an overlap without aligning its\n"
            "      long stretches with no anchors when 256-bp probes of them find\n"
            "      unrelated sequence costing more than the cap allows, given the\n"
            "      exact edits of the rest; overlaps it keeps align the same as\n"
            "      with 0, which aligns everything up to the cap\n"
            "    --index-parts <int>\n"
            "      default: 1\n"
            "      with the two-pass index, hold the minimizer positions of\n"
            "      this many ranges of reads one at a time and map every read\n"
            "      against each: less memory, the same overlaps\n"
            "    --two-pass-index-above <float>\n"
            "      default: 4.29\n"
            "      above this many gigabases of reads, count the minimizers while\n"
            "      sketching and fill the index in a second pass instead of keeping\n"
            "      every read's minimizers (less memory, ~2 extra minimizing passes);\n"
            "      0 always does\n"
            "    --spill-dir <string>\n"
            "      default: none (candidates stay in memory)\n"
            "      write correction candidates to files in this existing directory\n"
            "      during mapping, then select and align them one group of reads at\n"
            "      a time; with --internal-count the reads' qualities also wait\n"
            "      there from parsing until sketching; files are deleted once read\n"
            "      (needs about 250 B per candidate plus 1 B per base of disk)\n"
            "    --spill-groups <int>\n"
            "      default: 16\n"
            "      groups of reads for --spill-dir; more groups hold less in memory\n"
            "    --fastk-counts <string>\n"
            "      path to the precomputed FastK counts (used when --internal-count\n"
            "      is off); build FastK on the same reads for an apples-to-apples\n"
            "      comparison against --internal-count\n"
            "    -t, --threads <int>\n"
            "      default: 1\n"
            "      number of threads\n"
            "\n"
            "  Layout:\n"
            "    -X, --max-overlaps <long unsigned int>\n"
            "      default: 32\n"
            "      maximum number of overlaps that will be taken during find overlaps and create piles stage\n"
            "    -D, --disagreement <double>\n"
            "      default: 0.1\n"
            "      maximal percentage of different anntoated bases in overlaps\n"
            "    -R --valid-region <int>\n"
            "      default: 4\n"
            "      valid region minimal length\n"
            "    --cleaning-rounds <int>\n"
            "      default: 0\n"
            "      number of cleaning rounds\n"
            "    --min-unitig-size <int>\n"
            "      default: 9999\n"
            "      minimal unitig length\n"
            "    --ploidy <int>\n"
            "      default: 2\n"
            "      number of haplotypes\n"
            "\n"
            "  Phasing:\n"
            "    --ultralong-phasing <string>\n"
            "       path to ul reads used for phasing\n"
            "\n"
            "  Consensus:\n"
            "    --polishing-rounds <int>\n"
            "      default: 0\n"
            "      number of times racon is invoked\n";

}

int ProcessParameters(int argc, char **argv, Program_Parameters& param) {
  int arg;
  while ((arg = getopt_long(argc, argv, optstr.c_str(), options, nullptr)) != -1) {  // NOLINT
    switch (arg) {
      case opt_error_corrected_reads:
        param.error_corrected_reads = optarg;
        break;
      case opt_herro_snps:
        param.herro_snps_path = optarg;
        break;
      case opt_split:
        param.split = std::atoi(optarg);
        break;
      case opt_graphical_fragment_assembly:
        param.gfa_path = optarg;
        break;
      case opt_resume:
        param.resume = true;
        break;
      case opt_disable_checkpoints:
        param.checkpoints = false;
        break;
      case opt_version:
        std::cout << RAVEN_VERSION << std::endl;
        return 0;
      case opt_help:
        Help();
        return 0;
      case opt_output:
        param.root_path = optarg;
        {
          std::filesystem::path noext{""};
          std::filesystem::path path_prefix {param.root_path};
          path_prefix.replace_extension(noext);
          if (!path_prefix.has_filename())
            path_prefix /= "raven";
          param.root_path = path_prefix.string();

          param.gfa_path = param.root_path + "_" + param.gfa_path;
          param.gfa_after_overlap_graph_construction_filename = param.root_path + "_" + param.gfa_after_overlap_graph_construction_filename;
          param.gfa_after_construction_filename = param.root_path + "_" + param.gfa_after_construction_filename;
          param.gfa_after_transitive_filename = param.root_path + "_" + param.gfa_after_transitive_filename;
          param.gfa_after_bubble_filename = param.root_path + "_" + param.gfa_after_bubble_filename;
          param.gfa_after_force_filename = param.root_path + "_" + param.gfa_after_force_filename;
          param.gfa_post_construction_filename = param.root_path + "_" + param.gfa_post_construction_filename;
          param.gfa_post_cleaning_filename = param.root_path + "_" + param.gfa_post_cleaning_filename;
          param.gfa_unitig_graph_filename = param.root_path + "_" + param.gfa_unitig_graph_filename;

          param.paf_initial_overlaps_filename = param.root_path + "_" + param.paf_initial_overlaps_filename;
          param.paf_after_snp_filename = param.root_path + "_" + param.paf_after_snp_filename;
          param.paf_after_contained_filename = param.root_path + "_" + param.paf_after_contained_filename;
          param.paf_after_chimeric_filename = param.root_path + "_" + param.paf_after_chimeric_filename;
          param.paf_before_parsing_edges_filename = param.root_path + "_" + param.paf_before_parsing_edges_filename;

          param.cereal_filename = param.root_path + "_" + param.cereal_filename;
        }
        break;
      case opt_input_gfa:
        param.load_input_gfa = true;
        param.input_gfa_path = optarg;
        param.skip_contruction = true;
        param.skip_loading_fasta = true;
        break;
      case opt_input_paf:
        param.load_input_paf = true;
        param.input_paf_path = optarg;
        param.skip_contruction = true;
        break;
      case opt_paf:
        param.paf = true;
        break;
      case opt_load_paf:
        param.load_paf = optarg;
        break;
      case opt_load_gt_overlaps:
        param.gt_overlaps = optarg;
        break;
      case opt_print_gfa_seq:
        param.print_gfa_seq = true;
        break;
      case opt_kmer_len:
      case 'K':
        param.kmer_len = std::atoi(optarg);
        break;
      case opt_window_len:
      case 'W':
        param.window_len = std::atoi(optarg);
        break;
      case opt_frequency:
      case 'F':
        param.freq = std::atof(optarg);
        break;
      case opt_hpc:
      case 'H':
        param.hpc = true;
        break;
      case opt_bandwidth:
      case 'B':
        param.bandwidth = std::atoi(optarg);
        break;
      case opt_chain_n:
      case 'C':
        param.chain_n = std::atoi(optarg);
        break;
      case opt_match_n:
      case 'M':
        param.match_n = std::atoi(optarg);
        break;
      case opt_gap_size:
      case 'G':
        param.gap_size = std::atoi(optarg);
        break;
      case opt_fraction:
        param.freq = std::atof(optarg);
        break;
      case opt_coverage:
        param.coverage = std::atoi(optarg);
        param.coverage_set = true;
        break;
      case opt_hor_count:
        param.hor_count = std::atof(optarg);
        break;
      case opt_hor_percent:
        param.hor_percent = std::atof(optarg);
        break;
      case opt_nohap_containment:
        param.nohap_containment = std::atof(optarg);
        break;
      case opt_nohap_max_multicopy:
        param.nohap_max_multicopy = std::atof(optarg);
        break;
      case opt_left_align_gaps:
        param.left_align_gaps = true;
        break;
      case opt_trim_alignment_ends:
        param.trim_alignment_ends = true;
        break;
      case opt_index_parts:
        param.index_parts = std::max(1, std::atoi(optarg));
        break;
      case opt_minimizers:
        param.minimizers = true;
        break;
      case opt_no_fuse:
        param.no_fuse = true;
        break;
      case opt_internal_count:
        param.internal_count = true;
        break;
      case opt_bloom_gb:
        param.bloom_gb = std::atof(optarg);
        break;
      case opt_store_kmer_ids:
        param.store_kmer_ids = true;
        break;
      case opt_merge_fragments:
        param.merge_fragments = true;
        break;
      case opt_infix_align:
        param.infix_align = true;
        break;
      case opt_dump_overlaps_only:
        param.dump_overlaps_only = true;
        break;
      case opt_dump_all_overlaps:
        param.dump_all_overlaps = true;
        break;
      case opt_rf_model:
        param.rf_model_path = optarg;
        break;
      case opt_rf_window_size:
        param.rf_window_size = std::atoi(optarg);
        break;
      case opt_rf_top_k:
        param.rf_top_k = std::atoi(optarg);
        break;
      case opt_rf_any_overlap:
        param.rf_require_full_window = false;
        break;
      case opt_dump_rf_scores:
        param.dump_rf_scores = true;
        break;
      case opt_rf_sub_top_k:
        param.rf_sub_top_k = std::atoi(optarg);
        break;
      case opt_target_reads:
        param.target_reads_path = optarg;
        break;
      case opt_keep_reads:
        param.keep_reads_path = optarg;
        break;
      case opt_dump_cnn:
        param.dump_cnn_path = optarg;
        break;
      case opt_stop_after_sketch:
        param.stop_after_sketch = true;
        break;
      case opt_dump_candidates:
        param.dump_candidates_prefix = optarg;
        break;
      case opt_stop_after_containment:
        param.stop_after_containment = true;
        break;
      case opt_cnn_classes:
        param.cnn_classes_path = optarg;
        break;
      case opt_anchor_spacing:
        param.anchor_spacing = std::atoi(optarg);
        break;
      case opt_seed_spacing:
        param.seed_spacing = std::atoi(optarg);
        break;
      case opt_max_edit_rate:
        param.max_edit_rate = std::atof(optarg);
        break;
      case opt_early_reject:
        param.early_reject = std::atoi(optarg) != 0;
        break;
      case opt_two_pass_index_above:
        param.two_pass_index_bases =
            static_cast<std::uint64_t>(std::atof(optarg) * 1e9);
        break;
      case opt_spill_dir:
        param.spill_dir = optarg;
        break;
      case opt_spill_groups:
        param.spill_groups = std::max(1, std::atoi(optarg));
        break;
      case opt_fastk_counts:
        param.fastk_path = optarg;
        break;
      case opt_threads:
      case 't':
        param.num_threads = atoi(optarg);
        break;
      case opt_max_overlaps:
      case 'X':
        param.max_overlaps = std::atof(optarg);
        break;
      case opt_disagreement:
      case 'D':
        param.disagreement = std::atof(optarg);
        break;
      case opt_valid_region_length:
      case 'R':
        param.valid_region_length_threshold = std::atoi(optarg);
        break;
      case opt_valid_region_coverage:
        param.valid_region_coverage_threshold = std::atoi(optarg);
        break;
      case opt_cleaning_rounds:
        break;
      case opt_min_unitig_size:
        param.min_unitig_size = std::atoi(optarg);
        break;
      case opt_ploidy:
        param.ploidy = std::atoi(optarg);
        break;
      case opt_ultralong_phasing:
        param.ul_read_path = optarg;
        break;
      case opt_polishing_rounds:
        param.num_polishing_rounds = atoi(optarg);
        break;
      case opt_correction_overlaps:
        param.correction_overlaps = true;
        break;
      default:
        return 1;
    }
  }

  if (argc == 1) {
    Help();
    return 0;
  }

  if (optind >= argc && !param.skip_contruction) {
    std::cerr << "[raven::] error: missing input file!" << std::endl;
    return 0;
  }

  // checked now rather than when mapping starts, hours in
  if (!param.spill_dir.empty() && !std::filesystem::is_directory(param.spill_dir)) {
    std::cerr << "[raven::] error: --spill-dir " << param.spill_dir
              << " is not a directory!" << std::endl;
    return 0;
  }
  if (!param.target_reads_path.empty() &&
      !std::filesystem::is_regular_file(param.target_reads_path)) {
    std::cerr << "[raven::] error: --target-reads " << param.target_reads_path
              << " is not a file!" << std::endl;
    return 0;
  }
  if (!param.keep_reads_path.empty() &&
      !std::filesystem::is_regular_file(param.keep_reads_path)) {
    std::cerr << "[raven::] error: --keep-reads " << param.keep_reads_path
              << " is not a file!" << std::endl;
    return 0;
  }
  if (!param.keep_reads_path.empty() && !param.internal_count) {
    std::cerr << "[raven::] error: --keep-reads needs --internal-count"
              << std::endl;
    return 0;
  }

  param.sequence_path = argv[optind];

  return 1;
}
