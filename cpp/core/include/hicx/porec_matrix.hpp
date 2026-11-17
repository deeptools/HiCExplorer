// hicBuildMatrixPoreC: a contact matrix from Pore-C / HiPore-C / long-read
// ligation molecules, with the molecules kept in the same cool file.
//
// The molecules are the walks of hicMoleculeWalks (hicx/sv/molecule_walks.hpp:
// the same input readers, segment filters, merging of contiguous segments and edge
// classification). Every walk with at least two fragments is decomposed into
// fragment pairs in three ways:
//
//   all       every pair of fragments, n (n - 1) / 2 of an n-fragment molecule
//   adjacent  consecutive fragments of the walk, n - 1 pairs
//   weighted  every pair, each with weight 1 / (n - 1), so that the molecule
//             adds n / 2 contacts in total
//
// A fragment belongs to the bin of its midpoint. The pixel table of the cool
// holds the three decompositions as columns (count_all, count_adjacent,
// count_weighted) and the number of distinct molecules of the pixel
// (n_molecules); "count" is the decomposition selected with
// Decomposition. The molecules themselves are in the multi-way extension
// (hicx/multiway.hpp).

#ifndef HICX_POREC_MATRIX_HPP
#define HICX_POREC_MATRIX_HPP

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "hicx/sv/molecule_walks.hpp"

namespace hicx::porec {

enum class Decomposition { All, Adjacent, Weighted };

// Balancing of count, stored as the bin column "weight" of every resolution.
enum class Correction { None, Ice };

[[nodiscard]] const char* decomposition_name(Decomposition decomposition);

struct MatrixOptions {
    // Input kind and files, the segment filters, threads and batch size (the junction
    // settings and out_prefix of the walk options are not used).
    sv::MoleculeWalkOptions walk;
    std::string out_file;                       // .cool for one resolution, .mcool for several
    std::vector<std::int64_t> resolutions;      // bp
    std::string chromosome_sizes;               // two column file; empty: BAM header / table column
    std::vector<std::string> chromosomes;       // restrict and order; empty: all
    Decomposition decomposition = Decomposition::Adjacent;
    bool keep_read_names = false;
    std::int64_t triplets_min_count = 0;        // 0: no triplets
    std::int64_t triplets_min_resolution = 25000;
    std::int64_t triplets_max_fragments = 50;   // molecules with more fragments give no triplets
    std::string out_pairs;                      // 4DN pairs file ("" none; a name ending in .gz is compressed)
    std::string qc_folder;                      // QC.log is written there when given
    std::string tmp_dir;                        // sorting runs; empty: next to the output
    double memory_gb = 8.0;                     // in-memory budget of the pixel sorting
    std::string genome_assembly;
    Correction correction = Correction::None;
    std::int64_t ice_iterations = 500;
    // Bins whose coverage has a modified z-score outside these limits get weight 0 (hicCorrectMatrix --filterThreshold).
    double filter_lower = -1.5;
    double filter_upper = 5.0;
};

struct MatrixResult {
    std::string qc_text;                        // the QC table
    std::map<std::string, std::int64_t> counters;
    std::int64_t molecules = 0;                 // molecules with at least two fragments (stored)
    std::map<std::int64_t, std::int64_t> pixels;  // per resolution
};

// Builds the cool/mcool. Throws std::runtime_error on bad input.
[[nodiscard]] MatrixResult build_porec_matrix(const MatrixOptions& options);

}  // namespace hicx::porec

#endif  // HICX_POREC_MATRIX_HPP
