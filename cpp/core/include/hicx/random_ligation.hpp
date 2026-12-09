// Random-ligation floor of a Hi-C or Micro-C contact matrix
// (hicCorrectRandomLigation, new in HiCExplorer 4).
//
// Model. Random ligation joins two fragments independently of their position
// in the nucleus, so its expected count between bins i and j is proportional
// to the product of their visibilities, k v_i v_j, like the true contacts.
// Genome-wide matrix balancing removes v_i v_j, and because the balanced
// matrix of a non-negative symmetric matrix is unique (Sinkhorn-Knopp), ICE
// and KR both turn the random-ligation part into one constant c on every
// pixel. With the balanced rows scaled to sum 1 over the N valid bins:
//
//     B_ij = (1 - phi) T_ij + c,   phi = c N,
//
// T the true contact map (rows summing to 1) and phi the fraction of contacts
// that come from random ligation. In expectation T = (B - c) / (1 - phi);
// correct() below applies this to a sparse matrix.
//
// Estimation without a reference (trans intercept). The balanced matrix is
// averaged into coarse bins (estimation bin size, default 1 Mb), each coarse
// cell the mean of its valid fine pixels, so the noise stays c per cell. True
// trans contacts carry the compartment pattern, the noise does not: per pair
// of chromosomes (a, b) the cells are regressed on e_i e_j, e the leading
// eigenvector of the trans cells centred on their block means, giving an
// intercept I_ab and a slope S_ab. Across pairs I_ab = c + S_ab / beta when
// the compartment contrast beta is shared, so the weighted regression of I on
// S has intercept c. The estimate counts every contact without compartment
// structure, which is random ligation plus trans contacts without compartment
// signal.
//
// Estimation against a reference library of the same cell type. The target
// trans cells are regressed on the reference trans cells,
// y = alpha x + c. The reference is split into two halves by binomial thinning
// of its raw counts, and the second half instruments the first,
// alpha = cov(y, x2) / cov(x1, x2), which removes the attenuation the counting
// noise of the reference would cause. phi = c N is then the random ligation
// in excess of the reference.
//
// Prototype and validation: prototypes/random_ligation (REGISTRY.md).

#ifndef HICX_RANDOM_LIGATION_HPP
#define HICX_RANDOM_LIGATION_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "hicx/bins.hpp"
#include "hicx/sparse_matrix.hpp"

namespace hicx::random_ligation {

struct Options {
    // Bins whose log coverage lies further than this many MADs (scaled by
    // 1.4826) from the median are excluded, as are empty bins.
    double mad_threshold = 4.0;
    // Coarse bin size for the estimation, in bp.
    std::int64_t estimation_bin_size = 1'000'000;
    // A coarse bin is used when at least this fraction of its fine bins is valid.
    double min_coarse_fill = 0.5;
    // Genome-wide balancing.
    int balance_max_iterations = 2000;
    double balance_tolerance = 1e-6;
};

// Valid bins and genome-wide balancing weights. The balanced value of a pixel
// is raw * weights[i] * weights[j]; the balanced rows of the valid bins sum to 1.
struct Balancing {
    std::vector<char> valid;
    std::vector<double> weights;
    std::int64_t n_valid = 0;
    int iterations = 0;
    bool converged = false;
};

// Row sums of the symmetric matrix that `matrix` represents.
[[nodiscard]] std::vector<double> row_sums(const CsrMatrix& matrix);

// Valid bins: non-empty, within the MAD window of log coverage, and on a
// chromosome listed in `use` (all chromosomes when `use` is empty).
[[nodiscard]] std::vector<char> valid_bins(const CsrMatrix& matrix,
                                           const std::vector<CutInterval>& bins,
                                           const std::vector<std::string>& use,
                                           const Options& options);

[[nodiscard]] Balancing balance(const CsrMatrix& matrix, std::vector<char> valid,
                                const Options& options);

// Coarse trans cells: mean balanced value over the valid fine pixel pairs of
// each pair of coarse bins on different chromosomes. Cis cells are 0 and
// flagged by coarse_chrom.
struct CoarseTrans {
    std::int64_t size = 0;                 // K coarse bins in use
    std::vector<std::int32_t> coarse_chrom;  // chromosome index per coarse bin
    std::vector<double> mean;              // K*K, row major, symmetric
};
[[nodiscard]] CoarseTrans coarse_trans(const CsrMatrix& matrix,
                                       const std::vector<CutInterval>& bins,
                                       const Balancing& balancing, const Options& options);

struct Estimate {
    std::string method;        // "trans_intercept" or "reference"
    double c = 0.0;            // floor per balanced pixel
    double phi = 0.0;          // c * n_valid
    double phi_cap = 0.0;      // trans_share / random_trans_probability
    double trans_share = 0.0;  // trans share of the balanced matrix
    double random_trans_probability = 0.0;
    double alpha = 0.0;        // reference mode: scale of the reference
    std::int64_t n_valid = 0;
    std::int64_t coarse_bins = 0;
    std::int64_t chromosome_pairs = 0;
};

// Trans share of the balanced matrix and the probability that a uniformly
// placed pair of valid bins lies on two chromosomes.
void trans_statistics(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                      const Balancing& balancing, Estimate& estimate);

[[nodiscard]] Estimate estimate_trans_intercept(const CsrMatrix& matrix,
                                                const std::vector<CutInterval>& bins,
                                                const Balancing& balancing,
                                                const Options& options);

// Binomial thinning of the stored counts: each count n becomes Binomial(n, p),
// and the complement goes to `rest`. Deterministic for a given seed.
void thin(const CsrMatrix& matrix, double p, std::uint64_t seed, CsrMatrix& kept,
          CsrMatrix& rest);

[[nodiscard]] Estimate estimate_reference(const CsrMatrix& target,
                                          const CsrMatrix& reference,
                                          const std::vector<CutInterval>& bins,
                                          const Balancing& target_balancing,
                                          const std::vector<char>& valid,
                                          const Options& options, std::uint64_t seed);

// Expected balanced value per cis distance (per chromosome) and per pair of
// chromosomes, means over the valid pixel pairs, zeros included.
struct Expected {
    std::vector<std::int32_t> chrom;       // chromosome index per bin
    std::vector<std::int64_t> position;    // bin index within its chromosome
    std::vector<std::vector<double>> cis;  // [chrom][distance in bins]
    std::vector<double> trans;             // n_chrom * n_chrom
    std::int64_t n_chrom = 0;
};
[[nodiscard]] Expected expected_values(const CsrMatrix& matrix,
                                       const std::vector<CutInterval>& bins,
                                       const Balancing& balancing);

// Corrected matrix. Most pixels of a sequenced library are empty, so the
// floor cannot be subtracted pixel by pixel: its mass lies mostly on pixels
// holding no count. Instead each pixel keeps the share of its contacts that
// is signal in expectation: with E the expected balanced value of its
// distance (cis) or chromosome pair (trans), E = c + (1 - phi) T on average,
//
//     C_ij = B_ij (1 - c / E) / (1 - phi),
//
// which equals T in expectation along every diagonal and every trans block,
// keeps the matrix sparse and non-negative and does not amplify the counting
// noise. Values are scaled by `scale`; invalid bins are empty.
[[nodiscard]] CsrMatrix correct(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                                const Balancing& balancing, double c, double phi,
                                double scale);

}  // namespace hicx::random_ligation

#endif  // HICX_RANDOM_LIGATION_HPP
