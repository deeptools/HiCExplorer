// hicMatrixStructuralVariants: contact matrix evidence for structural variants.
//
// Scores junctions (read-level calls) against the balanced contact matrix and
// finds matrix-only candidates. The method is described in docs/tools/hicMatrixStructuralVariants.md.
// Balanced and raw values come from the cool layer (cool_adapter.hpp:
// cool_correction, for_each_balanced_raw_pixel_chunk); the chromosome layout,
// the mcool resolutions and the rank transform are the ones of matrix_qc.hpp and
// stats_ops.hpp, the threads those of parallel.hpp.

#ifndef HICX_MATRIX_SV_HPP
#define HICX_MATRIX_SV_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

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
    // Extra resolutions of the cis discovery (a windowed scan of all corners of a chromosome, calibrated like the coarse
    // scan); their candidates are refined at the finest resolution. Those that the matrix lacks are left out. 0 entries: none.
    std::vector<std::int64_t> discovery_resolutions = {25000, 50000};
    double discovery_proposal_z = 4;  // like proposalZ for the scans of the extra resolutions (0: calibrated corners only)
    // Copy-number layer: the raw coverage at cnv_resolution (the available resolution closest to it) is segmented and every
    // segment boundary is a candidate breakend.
    bool cnv = true;
    std::int64_t cnv_resolution = 50000;
    double cnv_penalty = 6.0;      // penalty of a segment in units of sigma^2 ln(n)
    double cnv_min_step = 0.5;     // smallest step (log2) between neighbouring segments
    std::int64_t cnv_min_bins = 5;
    bool cnv_anchored = false;     // also the corners with one breakend at a boundary and the other anywhere on the chromosome (cis)
    double cnv_min_z = 8.0;        // Poisson z of the raw counts of the predicted quadrant of a boundary pair
    double cnv_gain_log2 = 0.3;    // a breakend that keeps a segment this far (log2) above the genome and above its chromosome is a local gain; two of them need no decay
    double cnv_rescue_coverage = 0.15;  // masked bins with this fraction of the median coverage are used with coverage weights
    // Search modes and resources (docs/sv_resources_spec.md). Nothing here changes the output unless it is given.
    // Interval sources (--regionsFile, region resources) restrict the scored read junctions and the matrix-only
    // candidates to those with a breakend in an interval ("restrict") or only flag them ("relax"). Problem regions
    // (--problemFile, resources of the role problem) mark the events with a breakend in them as artefacts.
    sv::SelectionRequest selection;
    std::string regions_mode = "restrict";  // restrict or relax
    std::int64_t region_min_support = 0;    // > 0: inside an interval min_support is lowered to this when smaller
    std::string problem_mode = "add";       // add: problem regions and exclude_junctions; replace: problem regions instead
    bool drop_problem_regions = false;      // remove the events in problem regions instead of marking them
    unsigned threads = 4;
};

struct Result {
    std::string tsv;
    std::string bedpe;
    std::string ranked;  // the matrix_only and matrix_cnv rows, by score
    std::string copy_ratio;  // BEDGRAPH of the copy-number segments; empty without the layer
    std::size_t matrix_cnv = 0;           // candidates that only the copy-number layer proposed
    std::size_t read_junctions = 0;      // scored read junctions
    std::size_t skipped_junctions = 0;   // below min support or unknown chromosome handled in the table
    std::size_t both = 0;
    std::size_t read_only = 0;
    std::size_t matrix_only = 0;
    std::size_t matrix_secondary = 0;     // weaker corners inside the derivative block of a stronger event
    std::size_t matrix_subtelomeric = 0;  // candidates with both breakends near chromosome ends
    std::vector<std::string> messages;    // one line per resource file that was loaded
    bool has_regions = false;             // column in_region present
    bool has_problem = false;             // column in_problem_region present
    std::size_t outside_regions = 0;      // read junctions and candidates that restrict mode left out
    std::size_t in_problem = 0;           // events (rows) with a breakend in a problem region, dropped or marked
};

// Throws std::runtime_error with a message for the user.
[[nodiscard]] Result run(const Options& options);

}  // namespace hicx::matrixsv

#endif  // HICX_MATRIX_SV_HPP
