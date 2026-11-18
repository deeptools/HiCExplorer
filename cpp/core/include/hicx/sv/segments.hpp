// Duplicated or inserted segments for hicAllocateMultimappers (--segments).
//
// New in HiCExplorer 4.1. A segment is a stretch of the reference that the sample carries at more than one
// place: its original locus plus one or more copies at insertion sites (a dispersed insertion, a tandem
// duplication, an amplicon unit). The reads of the segment map uniquely to the one reference copy, but each
// pair with a mate in the segment comes from one of k copies. The candidates of such a pair are the copies; their
// contact probability with the other mate follows from the distance along the derivative chromosomes, which
// are the reference chromosomes with the copies inserted (DerivativeFrame). The weights of the copies are
// estimated by EM over all pairs of a segment (segment_em), pairs that cross a junction of a copy anchor it.

#ifndef HICX_SV_SEGMENTS_HPP
#define HICX_SV_SEGMENTS_HPP

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "hicx/mhic.hpp"

namespace hicx::sv {

struct SegmentCopy {
    std::string label;          // site as chrom:position and orientation, or the label of the table
    bool original = false;      // the locus of the reference
    std::int32_t tid = -1;      // chromosome of the site
    std::int64_t cut = 0;       // 0-based: the copy is inserted between the bases cut - 1 and cut
    bool reverse = false;       // the copy is inserted as reverse complement
};

struct DuplicatedSegment {
    std::string name;
    std::int32_t tid = -1;
    std::int64_t start = 0;     // 0-based, half-open
    std::int64_t end = 0;
    std::vector<SegmentCopy> copies;  // [0] is the original locus
    std::int64_t length() const { return end - start; }
};

struct SegmentTable {
    std::vector<DuplicatedSegment> segments;
    [[nodiscard]] bool empty() const { return segments.empty(); }
};

// Table with one line per copy: segment, chrom, start, end, siteChrom, sitePos, orientation[, label]
// (start 0-based, end exclusive; sitePos 0-based: the copy lies before this base; orientation + or -).
// '#' lines and a header line starting with "segment" are skipped. Throws std::runtime_error.
[[nodiscard]] SegmentTable load_segments(const std::string& path, const std::unordered_map<std::string, std::int32_t>& ids);

struct DeriveOptions {
    std::int64_t min_length = 1000;
    std::int64_t max_length = 10'000'000;
    std::int64_t site_tolerance = 1000;  // the two breakends at the insertion site may be this far apart
};

// Segments from junctions of hicFindJunctions: two junctions that join the two sides of one site to the two
// ends of one segment are a dispersed insertion (orientation from the ends that are joined), one junction
// that joins the right end of a stretch to its left start on one chromosome is a tandem duplication. The
// result is ordered by the support (smaller support of the two junctions) in descending order.
[[nodiscard]] SegmentTable derive_segments(const std::vector<mhic::Junction>& junctions,
                                           const std::vector<std::string>& chrom_names, const DeriveOptions& options);

[[nodiscard]] std::string format_segments(const SegmentTable& table, const std::vector<std::string>& chrom_names);

// The reference chromosomes with every copy inserted. Coordinates of the derivative chromosome are the
// reference coordinates plus the length of the copies inserted before.
class DerivativeFrame {
  public:
    DerivativeFrame() = default;
    explicit DerivativeFrame(const SegmentTable& table);
    DerivativeFrame(const DerivativeFrame&) = delete;
    DerivativeFrame& operator=(const DerivativeFrame&) = delete;
    DerivativeFrame(DerivativeFrame&&) = default;
    DerivativeFrame& operator=(DerivativeFrame&&) = default;

    // Bases inserted before the reference position pos of chromosome tid.
    [[nodiscard]] std::int64_t shift(std::int32_t tid, std::int64_t pos) const;
    // Derivative coordinate of a position of segment `segment` placed in copy `copy` (0: the original locus).
    // center is a reference coordinate inside the segment. Writes the chromosome of the copy to *tid.
    [[nodiscard]] std::int64_t place(std::size_t segment, std::size_t copy, std::int64_t center, std::int32_t* tid) const;
    // Derivative coordinate of the leftmost base of an alignment [pos, pos + length) of the segment placed in the
    // copy (an alignment in a reverse copy keeps its bases mirrored). Writes the chromosome of the copy to *tid.
    [[nodiscard]] std::int64_t place_interval(std::size_t segment, std::size_t copy, std::int64_t pos, std::int64_t length,
                                              std::int32_t* tid) const;
    // shift() of the site of the copy (the frame of the left flank of the insertion).
    [[nodiscard]] std::int64_t site_shift(std::size_t segment, std::size_t copy) const;
    // Distance along the derivative chromosome between the position of the segment in the copy and a reference
    // position elsewhere; -1 when they are on different chromosomes.
    [[nodiscard]] std::int64_t distance(std::size_t segment, std::size_t copy, std::int64_t center, std::int32_t other_tid,
                                        std::int64_t other_center) const;

  private:
    struct Insertion {
        std::int64_t cut = 0;
        std::int64_t length = 0;
        std::int64_t before = 0;  // length of the insertions before this one on the chromosome
        std::size_t segment = 0;
        std::size_t copy = 0;
    };
    const SegmentTable* table_ = nullptr;
    std::unordered_map<std::int32_t, std::vector<Insertion>> by_chrom_;
    std::vector<std::vector<const Insertion*>> lookup_;  // [segment][copy]
};

// The segment that contains a position (the one with the smaller start when several do), -1 for none.
class SegmentIndex {
  public:
    SegmentIndex() = default;
    explicit SegmentIndex(const SegmentTable& table);
    [[nodiscard]] int find(std::int32_t tid, std::int64_t center) const;

  private:
    struct Interval {
        std::int64_t start, end;
        int segment;
    };
    std::unordered_map<std::int32_t, std::vector<Interval>> by_chrom_;
};

// ---- EM over the copies ----------------------------------------------------------------------------------

struct SegmentPairData {
    std::uint32_t segment = 0;
    std::int32_t anchored = -1;       // copy fixed by a read that crosses a junction, -1 for none
    std::vector<double> likelihood;   // contact probability of the partner for each copy of the segment
};

struct SegmentEmResult {
    std::vector<std::vector<double>> weights;     // per segment: weight of each copy
    std::vector<std::vector<double>> posterior;   // per pair: posterior of each copy
    int iterations = 0;
};

// weights_c <- mean over the pairs of the segment of the posterior of copy c, posterior of copy c of a pair
// proportional to weights_c * likelihood_c; anchored pairs have posterior 1 for their copy. uniform: the weights
// stay equal (control of the evaluation).
[[nodiscard]] SegmentEmResult segment_em(const std::vector<SegmentPairData>& pairs, const SegmentTable& table, bool uniform,
                                         int max_iterations = 500, double tolerance = 1e-9);

// log10 of the probability that a Poisson variable with the given mean reaches at least `observed`.
[[nodiscard]] double poisson_log10_upper_tail(std::int64_t observed, double mean);

}  // namespace hicx::sv

#endif  // HICX_SV_SEGMENTS_HPP
