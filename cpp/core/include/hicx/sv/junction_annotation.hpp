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
// confidence (given with --repeatBed or --panelOfNormals, only for large events:
// interchromosomal or at least `large_bp` apart, "." otherwise) is "low" when
//   * a breakend lies in a repeat (repeat_context one or both) and the call has no
//     unique anchors, i.e. not both mapq_best >= anchor_mapq and unique_reads >=
//     anchor_reads (reason repeat_one / repeat_both), unless it has at least
//     rescue_support molecules (off by default), or
//   * pon_low is set and the call is pon_recurrent in at least pon_min_libraries
//     panel libraries (reason pon),
// and "high" otherwise. Without the uniqueness evidence (a table annotated without
// the BAM and without mapq_best/unique_reads columns) a repeat call has no unique
// anchors. The default thresholds were chosen on U-937 against nanopore reads.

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
    std::int32_t anchor_mapq = 50;                    // unique anchors: best per-read minimum MAPQ ...
    std::int32_t anchor_reads = 5;                    // ... and this many unambiguous reads
    std::int32_t rescue_support = 0;                  // molecules that rescue a repeat call; 0: off
    bool pon_low = false;                             // pon_recurrent calls are low confidence
    std::int32_t pon_min_libraries = 1;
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
    bool has_anchor_evidence = false;  // mapq_best and unique_reads are known (table: columns present)
    std::int32_t rescue_support = -1;  // >= 0: replaces AnnotationOptions::rescue_support for this call (--regionMinSupport)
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

// Annotates an existing junction table (the output of hicFindJunctions, with or
// without the uniqueness columns): the comment and header lines are kept, the
// repeat, panel and confidence columns are appended to the header and to every
// call. mapq_best and unique_reads of the table are used for the confidence.
// Throws std::runtime_error.
[[nodiscard]] std::string annotate_junction_table(const std::string& path, const AnnotationOptions& options);

// DUST score of a sequence (sum over triplets of c(c-1)/2 divided by the number of
// triplets minus one; 0 for fewer than two triplets, non-ACGT triplets skipped).
[[nodiscard]] double dust_score(const char* seq, std::size_t length);

}  // namespace hicx::sv

#endif  // HICX_SV_JUNCTION_ANNOTATION_HPP
