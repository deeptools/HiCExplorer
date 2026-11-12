// Repeat context, panel of normals and confidence of large junctions
// (hicFindJunctions --repeatBed, --panelOfNormals, --uniqueness).
//
// Read junctions between interspersed repeats (L1, Alu, SVA, LTR/ERV elements,
// satellites) are mostly mismapping artefacts: a split read is placed on two
// copies of the family and the copies are not the ones that are joined in the
// genome. Three kinds of evidence are added to every call as extra columns.
//
//   repeat:      for each breakend the class of the nearest selected repeat element
//                within `window` bp (or "."), and repeat_context none / one / both.
//   uniqueness:  the best minimum MAPQ of the two pieces, the fraction of reads whose
//                primary record has alternative placements (XA), the number of
//                reads without alternatives and with good MAPQ, and the DUST
//                low-complexity score of the pieces.
//   panel:       junctions of unrelated libraries; a call whose two breakends lie
//                within `pon_tolerance` bp of a call of the panel, on the same sides,
//                is pon_recurrent.
//
// confidence (only for large events: interchromosomal or at least `large_bp`
// apart, "." otherwise) is "low" when the call is pon_recurrent, or when both
// breakends lie in repeats and the junction is neither supported by at least
// `both_min_support` molecules nor by at least `both_min_unique` reads with
// unambiguous placement; "high" otherwise. filter_reason names the rule.

#ifndef HICX_SV_JUNCTION_ANNOTATION_HPP
#define HICX_SV_JUNCTION_ANNOTATION_HPP

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace hicx::sv {

struct AnnotationOptions {
    std::string repeat_bed;                           // empty: no repeat columns
    std::vector<std::string> repeat_classes = {"L1", "Alu", "SVA", "LTR", "Satellite"};
    std::int32_t repeat_window = 300;
    std::vector<std::string> panel;                   // junction tables of other libraries
    std::int32_t pon_tolerance = 1000;
    std::int32_t pon_min_support = 2;
    bool uniqueness = false;                          // the caller fills the uniqueness evidence
    std::int32_t unique_mapq = 30;
    std::int64_t large_bp = 1'000'000;
    std::int32_t both_min_support = 1'000'000;        // repeat-repeat calls need this many molecules ...
    std::int32_t both_min_unique = 1'000'000;         // ... or this many unambiguous reads
    [[nodiscard]] bool any() const { return !repeat_bed.empty() || !panel.empty() || uniqueness; }
};

// One call as the annotation sees it.
struct CallView {
    std::string chrom1, chrom2;
    std::int64_t pos1 = 0, pos2 = 0;
    char side1 = 'L', side2 = 'L';
    std::int32_t support = 0;
    bool has_uniqueness = false;
    std::int32_t support_reads = 0;
    std::int32_t mapq_best = 0, xa_reads = 0, unique_reads = 0, dust3_sum = 0;
};

class JunctionAnnotator {
  public:
    // Reads the repeat BED and the panel tables. Throws std::runtime_error.
    explicit JunctionAnnotator(const AnnotationOptions& options);
    ~JunctionAnnotator();
    JunctionAnnotator(const JunctionAnnotator&) = delete;
    JunctionAnnotator& operator=(const JunctionAnnotator&) = delete;

    // The names of the added columns, in order.
    [[nodiscard]] std::vector<std::string> columns() const;
    // The values of the added columns for one call, in the order of columns().
    [[nodiscard]] std::vector<std::string> annotate(const CallView& call) const;
    // Number of repeat elements kept / junctions in the panel (for the log).
    [[nodiscard]] std::size_t repeat_elements() const;
    [[nodiscard]] std::size_t panel_junctions() const;

  private:
    struct Impl;
    Impl* impl_;
};

// Annotates an existing junction table (the output of hicFindJunctions, without
// annotation columns): the comment and header lines are kept, the columns of the
// annotator are appended to the header and to every call. The uniqueness columns
// are not available here (they need the reads). Throws std::runtime_error.
[[nodiscard]] std::string annotate_junction_table(const std::string& path, const AnnotationOptions& options);

// DUST score of a sequence (sum over triplets of c(c-1)/2 divided by the number of
// triplets minus one; 0 for fewer than two triplets, non-ACGT triplets skipped).
[[nodiscard]] double dust_score(const char* seq, std::size_t length);

}  // namespace hicx::sv

#endif  // HICX_SV_JUNCTION_ANNOTATION_HPP
