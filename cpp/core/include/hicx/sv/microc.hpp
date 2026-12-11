// Micro-C / Omni-C mode of the read level structural variant tools (--assay microc).
//
// Restriction enzyme Hi-C separates ligations from genomic junctions by the
// filled-in ligation motif at the split point and by restriction sites at both
// breakends. MNase or DNase fragmentation has no motif: a ligation and a genomic
// junction look identical in a single read. The discriminating signal lies
// across molecules. A genomic junction is part of the DNA sequence, so every
// independent molecule splits at the identical base pair (with different outer
// ends and ligation partners). A ligation joins two MNase ends, so independent
// molecules rarely share both exact split positions.
//
// This header holds what the junction caller (hicFindJunctions), the small
// variant caller (hicFindSmallVariants) and the walk tool (hicMoleculeWalks)
// share in this mode:
//   * molecules: observations of one read pair (read name) are one molecule, and
//     observations that share the outer read ends are PCR duplicates of one
//     molecule;
//   * the null model: the probability that two independent ligation molecules
//     that join the same two windows share both exact split positions. A
//     ligation joins two independent MNase ends, so beyond the window size the
//     probability is the product of the frequencies with which each breakend
//     position is hit by splits of any partner (measured from the library, the
//     molecules of the call left out). Below the window size the two ends are
//     not independent (ends of one nucleosomal fragment), and the probability is
//     the collision rate of molecule pairs in the library by distance bin
//     (cis, two bins per octave), cross-fitted over two halves of the chromosomes;
//   * the recurrence test: a Poisson upper tail of the number of molecules at
//     the modal position given the expected number, with Benjamini-Hochberg
//     q-values.

#ifndef HICX_SV_MICROC_HPP
#define HICX_SV_MICROC_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <string>
#include <string_view>
#include <vector>

#include "hicx/sv/junction.hpp"

namespace hicx::sv {

inline constexpr std::int32_t kLocusBin = 10000;  // bp of a partner locus

// Identifier of the 10 kb bin of a position; never 0.
[[nodiscard]] inline std::uint64_t locus_id(std::int32_t chrom, std::int64_t pos) noexcept {
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(chrom)) << 36) |
           static_cast<std::uint64_t>(pos / kLocusBin + 1);
}

// 64 bit hash of a read name up to the first '/' (the mates of a pair carry
// the same name, or the same name with /1 and /2).
[[nodiscard]] std::uint64_t read_name_hash(const char* qname) noexcept;

// What the caller records for a junction observation in this mode (parallel to
// the observation vector).
struct MicrocExtra {
    std::uint64_t name_hash = 0;
    std::int32_t own_chrom = -1;  // primary record of the read: chromosome id, position, strand
    std::int32_t own_pos = 0;
    std::uint8_t own_reverse = 0;
    std::uint8_t joints = 0;                    // joints of the whole read that passed the quality filters
    std::array<std::uint64_t, 2> other{};       // loci of the pieces of the read that are not the two of the joint
    // 5' end of the read (its start in sequencing direction): chromosome id (-1: unknown), reference position and
    // strand. Duplicates of one cluster (PCR, optical) share it; the 3' end of the read is not used because the
    // aligner clips it differently when the base calls at the end of a long read differ.
    std::int32_t start_chrom = -1;
    std::int32_t start_pos = 0;
    std::uint8_t start_reverse = 0;
};

// A split read of the library (any joint), for the multi-joint rate.
struct ReadJoints {
    std::uint64_t name_hash = 0;
    std::uint8_t joints = 0;
};

// A record found by name in the second pass: the mate of a molecule.
struct MateHit {
    std::uint64_t name_hash = 0;
    std::int32_t chrom = -1;
    std::int32_t pos = 0;
    std::uint8_t reverse = 0;
    std::uint8_t joints = 0;
    std::array<std::uint64_t, 4> loci{};  // 10 kb loci of the primary piece and of the SA pieces (0 = none)
};

struct MicrocOptions {
    std::int32_t min_exact = 3;     // --minExactMolecules
    double fdr = 0.01;              // --assayFDR
    std::int32_t window = 1000;     // bp of the null cells and of the window around a call
    bool heldout = true;            // cross-fit the null over two halves of the chromosomes
    bool keep_ligation = false;     // also report calls classified as ligation
    std::int32_t min_support = 2;
    std::int32_t cluster_distance = 10;
    // --regionMinSupport: the threshold (min_support, min_exact) of a call whose breakends are given; empty: the
    // threshold itself.
    std::function<std::int32_t(std::int32_t threshold, const Breakend& first, const Breakend& second)> lower;
    // Optional contact density hint (--matrix): the number of split molecules expected between the two
    // windows from the contact matrix. The window count of a call is the larger of the observed one and the hint,
    // so that a sparse window does not make a recurrence look significant. Called from one thread.
    std::function<double(std::int32_t chrom1, std::int32_t pos1, std::int32_t chrom2, std::int32_t pos2)> density;
};

enum class AssayClass : std::uint8_t { Ligation = 0, Uncertain = 1, Genomic = 2 };
[[nodiscard]] const char* assay_class_name(AssayClass c) noexcept;

// One bin of the null curve.
struct NullBin {
    std::int32_t index = 0;
    double pairs[3] = {0, 0, 0};       // molecule pairs sharing a window pair: half 0, half 1, all
    double collisions[3] = {0, 0, 0};  // of these, pairs that share both exact positions
    double independent = 0;            // collisions expected if the two breakends were independent (all chromosomes)
};

// Distance bin: 0 is trans, 1 + floor(2 log2(d + 1)) for a cis distance d.
inline constexpr int kNullBins = 64;
[[nodiscard]] int null_bin_of(bool trans, std::int64_t distance) noexcept;
[[nodiscard]] double null_bin_lower_distance(int bin) noexcept;

struct MicrocCall {
    JunctionCluster cluster;                  // modal position, support_dedup and support_reads of the cluster
    std::int32_t exact_molecules = 0;
    std::int32_t cluster_molecules = 0;       // molecules over the whole cluster (any position within the tolerance)
    double position_spread = 0;               // bp, larger MAD of the two breakends over the cluster
    std::int32_t window_molecules = 0;        // molecules whose breakends lie in the windows around the call
    std::int32_t window_points = 0;           // distinct exact positions among them
    double expected = 0;                      // ligation_expected
    double p = 1;
    double q = 1;
    AssayClass klass = AssayClass::Ligation;
    // filled by the second pass
    std::int32_t partner_loci = 0;
    std::int32_t multi_joint_molecules = 0;
    // observations of the modal position (indices into the observation vector)
    std::vector<std::uint32_t> point_members;
};

struct MicrocStage1 {
    std::vector<MicrocCall> calls;            // clusters with >= 2 exact molecules (and ligation clusters with keep_ligation)
    std::vector<NullBin> null_curve;          // kNullBins bins
    std::int64_t clusters = 0;
    std::int64_t points = 0;                  // distinct exact positions
    std::int64_t exact2_clusters = 0;         // clusters with at least two exact molecules (the tested family)
    std::int64_t molecules = 0;               // molecules over all points
};

// Clusters the observations (tolerance cluster_distance, from the lowest
// position), counts exact molecules at the modal position, estimates the null
// and tests. Deterministic: the result depends only on the observations.
[[nodiscard]] MicrocStage1 microc_stage1(const std::vector<JunctionObservation>& observations,
                                         const std::vector<MicrocExtra>& extras, const MicrocOptions& options);

// The names (hashes) of the molecules of the calls that are reported.
[[nodiscard]] std::vector<std::uint64_t> microc_mate_names(const MicrocStage1& stage,
                                                           const std::vector<MicrocExtra>& extras,
                                                           const MicrocOptions& options);

// Fills partner_loci and multi_joint_molecules of the reported calls from the
// mates found in the second pass (hits sorted by name hash).
void microc_stage2(MicrocStage1& stage, const std::vector<JunctionObservation>& observations,
                   const std::vector<MicrocExtra>& extras, const std::vector<MateHit>& hits,
                   const MicrocOptions& options);

// Library level multi-joint rate: read pairs (by name) with joints >= 1, with at
// least two joints (over both mates), and the same two numbers outside the
// names in `excluded` (sorted hashes of the molecules of genomic calls).
struct MultiJointRate {
    std::int64_t split_pairs = 0;
    std::int64_t multi_pairs = 0;
    std::int64_t split_pairs_outside = 0;
    std::int64_t multi_pairs_outside = 0;
};
[[nodiscard]] MultiJointRate multi_joint_rate(std::vector<ReadJoints> reads,
                                              const std::vector<std::uint64_t>& excluded);

// Poisson P(X >= m) for mean lambda.
[[nodiscard]] double poisson_upper_tail(std::int64_t m, double lambda) noexcept;

// Text of the null curve (one line per bin with data): bin, lower distance,
// pairs and collisions of the two halves, rho of the pooled data.
[[nodiscard]] std::string format_null_curve(const std::vector<NullBin>& curve);

// Distinct molecules among observations: observations of one read name and
// observations with identical outer read ends are one molecule. Returns the
// number of molecules; `component` (optional) receives one id per index.
[[nodiscard]] std::int32_t count_molecules(const std::vector<std::uint32_t>& members,
                                           const std::vector<JunctionObservation>& observations,
                                           const std::vector<MicrocExtra>& extras,
                                           std::vector<std::int32_t>* component = nullptr);

}  // namespace hicx::sv

#endif  // HICX_SV_MICROC_HPP
