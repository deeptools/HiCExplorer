// hicMatrixSV: contact matrix evidence for structural variants.
//
// Scores junctions (read-level calls) against the balanced contact matrix and
// finds matrix-only candidates. The method is described in docs/tools/hicMatrixSV.md.
// Balanced and raw values come from the cool layer (cool_adapter.hpp:
// cool_correction, for_each_balanced_raw_pixel_chunk); the chromosome layout,
// the mcool resolutions and the rank transform are the ones of matrix_qc.hpp and
// stats_ops.hpp, the threads those of parallel.hpp.

#ifndef HICX_MATRIX_SV_HPP
#define HICX_MATRIX_SV_HPP

#include <cstdint>
#include <string>
#include <vector>

namespace hicx::matrixsv {

struct Options {
    // cool or mcool paths or cool URIs; the resolutions of all of them are used.
    std::vector<std::string> matrices;
    // Empty: 10000 and 100000 when present, else the two closest.
    std::vector<std::int64_t> resolutions;
    std::string junctions;                    // empty: no read junctions
    std::string junction_format = "hicexplorer";  // or "bedpe"
    std::int64_t min_support = 1;
    bool detect = true;
    std::int64_t min_cis_distance = 2000000;
    std::int64_t quadrant_bins = 0;  // 0: 10 at the finer resolutions, 5 at the coarsest
    double min_obs_exp = 2.0;
    double min_ratio = 1.5;
    std::int64_t band_max_distance = 0;  // cis scan at the finest resolution up to this distance; 0 off (see docs)
    double band_proposal_z = 0;  // like proposalZ for the band scan
    double proposal_z = 3.0;  // coarse corners above this null z are proposed to the finest resolution even when the calibration rejects them; 0 off
    double min_spread = 0.5;  // detected candidates: fraction of the rows and of the columns of the quadrant above obs/exp 1.5
    double score_fdr = 0.05;  // a junction is supported when its BH q is at most this
    double detect_fdr = 0.01;  // a detected candidate needs a BH q at most this
    std::int64_t match_tolerance = 2;  // coarse bins
    std::int64_t exclude_corner_bp = 20000;  // the pixels this close to the corner are left out of the quadrants
    std::int64_t min_end_distance = 2000000;  // candidates with both breakends this close to a chromosome end are subtelomeric
    std::int64_t secondary_window = 10000000;  // derivative block of an event: its predicted quadrant up to this far; 0 off
    std::string exclude_junctions;  // BEDPE panel of normals: matching events are artefacts
    std::string weight_column = "weight";
    unsigned threads = 4;
};

struct Result {
    std::string tsv;
    std::string bedpe;
    std::string ranked;  // the matrix_only rows, by score
    std::size_t read_junctions = 0;      // scored read junctions
    std::size_t skipped_junctions = 0;   // below min support or unknown chromosome handled in the table
    std::size_t both = 0;
    std::size_t read_only = 0;
    std::size_t matrix_only = 0;
    std::size_t matrix_secondary = 0;     // weaker corners inside the derivative block of a stronger event
    std::size_t matrix_subtelomeric = 0;  // candidates with both breakends near chromosome ends
};

// Throws std::runtime_error with a message for the user.
[[nodiscard]] Result run(const Options& options);

}  // namespace hicx::matrixsv

#endif  // HICX_MATRIX_SV_HPP
