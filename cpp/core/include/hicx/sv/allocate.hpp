// Allocation of multimapping Hi-C read pairs (hicAllocateMultimappers).
//
// (a) mHi-C (hicx/mhic.hpp) on the reference genome. (b) The same model with the
// distance prior computed on the rearranged genome: the genomic distance of the two
// ends of a candidate pair is the smaller of the reference distance and the distance
// along the derivative chromosome of a called junction (Rearrangement).
//
// Input: the two per-mate BAM files of a Hi-C library (same reads, same order, as
// hicBuildMatrix and hicPrepareVariantBam read them), aligned with alternative hits
// in the XA tag. Output: the posterior of every candidate bin pair of every multi
// read pair, one table row per multi read pair with the allocation made, and the
// two BAM files with the allocated mates moved to the chosen alignment. The BAM
// files have the records of the input in the input order, so that they replace the
// input in hicPrepareVariantBam and hicFindJunctions.

#ifndef HICX_SV_ALLOCATE_HPP
#define HICX_SV_ALLOCATE_HPP

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct AllocateOptions {
    std::string mate1;                     // empty with walks of a long-read source
    std::string mate2;
    std::string out_prefix;
    std::int64_t bin_size = 10000;
    std::int64_t min_distance = -1;      // intra-chromosomal pairs closer than this are dropped; -1: 2 * bin_size
    std::int32_t unique_mapq = 24;       // unique: mapped, MAPQ above this, no XA
    std::vector<std::string> chromosomes;  // empty: every reference of the header
    double threshold = 0.5;
    int spline_bins = 150;
    int passes = 2;
    std::int64_t prior_min_distance = -1;  // -1: bin_size
    std::int64_t prior_max_distance = -1;  // -1: none
    std::string bias_file;                 // optional Fit-Hi-C bias file (chrom, midpoint, bias)
    std::string prior_file;                // optional: use this prior instead of fitting one
    std::vector<std::string> junctions;    // (b): hicFindJunctions tables
    std::int64_t min_support = 3;
    std::int64_t derivative_window = 2'000'000;
    bool write_bam = true;
    std::int32_t allocated_mapq = 30;
    bool best_score_candidates = false;    // --candidates bestScore
    std::int32_t score_tolerance = 0;      // --scoreTolerance
    std::int32_t unallocated_mapq = -1;  // >= 0: MAPQ of the multimapping mates of pairs that are not allocated; -1: unchanged
    std::string walks;                     // molecule walk table (hicexplorer-walks): all unique segments of a molecule anchor
    bool walk_adjacent_anchors = false;    // with walks: only the nearest unique segment on each side in the walk anchors a segment
    std::string mhic_dir;                  // when not empty: the files of the mHi-C pipeline (validPairs, step 4)
    // Search modes and resources (docs/sv_resources_spec.md, section 6).
    SelectionRequest selection;            // --regionsFile, --problemFile, --resources, --resourceDir
    std::string regions_mode = "restrict"; // restrict: only multimapping pairs with a candidate in an interval are allocated
    std::int64_t region_min_support = 0;   // > 0: a junction with a breakend in an interval needs min(minSupport, this)
    bool drop_problem_regions = false;     // multimapping pairs with a candidate in a problem region are not allocated
    // Duplicated or inserted segments (--segments), new in HiCExplorer 4.1, see hicx/sv/segments.hpp.
    std::string segments;                       // table of the segments and their copies
    bool segments_from_junctions = false;       // derive the segments from the --junctions tables
    std::int64_t segment_min_length = 1000;     // derived segments
    std::int64_t segment_max_length = 10'000'000;
    std::int64_t segment_site_tolerance = 1000;
    std::string segment_allocation = "em";      // em | uniform (control: equal weights, no anchors)
    double original_copies = 2.0;               // copies of the original locus, for the copy number estimate
    std::int64_t segment_test_window = 500'000; // half width of the window around a site of the presence test
    std::int64_t anchor_tolerance = 200;        // split read within this distance of a breakend and a segment edge
    unsigned int threads = 4;
};

struct AllocateResult {
    std::map<std::string, std::int64_t> counters;
    std::string summary;  // text of the summary table
    std::vector<std::string> messages;  // one line per resource file loaded, for the log of the tool
};

// Throws std::runtime_error.
AllocateResult allocate_multimappers(const AllocateOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_ALLOCATE_HPP
