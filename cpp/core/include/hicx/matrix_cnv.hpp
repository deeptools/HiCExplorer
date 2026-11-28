// Copy-number layer of hicMatrixStructuralVariants: the raw coverage of a Hi-C matrix per bin and its segmentation.
// The method is described in docs/tools/hicMatrixStructuralVariants.md.

#ifndef HICX_MATRIX_CNV_HPP
#define HICX_MATRIX_CNV_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "hicx/cool_adapter.hpp"

namespace hicx::matrixcnv {

struct Options {
    double penalty = 6.0;        // penalised least squares: the penalty of a segment is penalty * sigma^2 * ln(n)
    double min_step = 0.5;       // adjacent segments whose levels differ by less (log2) are merged
    std::int64_t min_bins = 5;   // shortest segment (in valid bins)
    double min_coverage = 0.2;   // bins with a coverage below this fraction of the median are left out
};

struct Segment {
    std::int64_t first_bin = 0;  // chromosome-local, the first bin of the segment
    std::int64_t end_bin = 0;    // one past the last bin; the segments of a chromosome tile it
    double log2 = 0;             // median log2 coverage relative to the genome baseline
    std::int64_t valid_bins = 0;
};

struct Profile {
    std::int64_t res = 0;
    std::vector<std::string> names;
    std::vector<std::int64_t> lengths;               // bp
    std::vector<std::vector<Segment>> segments;      // per chromosome
    std::vector<std::vector<char>> low;              // per chromosome and bin: coverage below the floor (gap, centromere)
    std::vector<double> chrom_log2;                  // per chromosome: median of its segment levels (weighted by bins)
    double sigma = 0;                                // noise of the coverage (log2)
    double baseline = 0;                             // log2 coverage of the diploid baseline before centring

    // log2 ratio of the segment that holds the chromosome-local bin; 0 where there is none
    [[nodiscard]] double log2_at(std::size_t chrom, std::int64_t bin) const;
    // whether a bin within `radius` bins of `bin` has a coverage below the floor
    [[nodiscard]] bool low_near(std::size_t chrom, std::int64_t bin, std::int64_t radius) const;
    [[nodiscard]] double log2_at_bp(std::size_t chrom, std::int64_t pos) const;
};

// The sum of the raw counts of every row of the symmetric matrix (each pixel counted for both of its bins, a diagonal
// pixel once), including the bins that the balancing masked. Deterministic for any number of threads.
[[nodiscard]] std::vector<double> raw_marginals(const CoolFile& cool, unsigned threads);

// Segments the coverage of every chromosome. `first_bin` has one entry more than the chromosomes.
[[nodiscard]] Profile segment_coverage(const std::vector<double>& coverage, const std::vector<std::string>& names,
                                       const std::vector<std::int64_t>& lengths, const std::vector<std::int64_t>& first_bin,
                                       std::int64_t res, const Options& options, unsigned threads);

// chrom, start, end, copy ratio (2^log2) of every segment; the track line names the resolution.
[[nodiscard]] std::string to_bedgraph(const Profile& profile);

}  // namespace hicx::matrixcnv

#endif
