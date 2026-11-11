// Consensus sequences of reads that share a locus or overlap each other
// (hicFindInsertions): the column wise majority of soft clips that start at the
// same breakpoint, and a small greedy overlap assembly of unplaced reads.

#ifndef HICX_SV_CONSENSUS_HPP
#define HICX_SV_CONSENSUS_HPP

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace hicx::sv {

// Majority consensus of sequences that are aligned at one end. from_end false:
// column i is the i-th base of every sequence (soft clips to the right of a
// breakpoint start at the breakpoint); true: sequences are aligned at their last
// base and the result is returned in reading order (clips to the left of a
// breakpoint end at the breakpoint). A column needs at least min_depth
// sequences, and its majority base at least min_fraction of them; the
// consensus stops at the first column that fails.
[[nodiscard]] std::string pileup_consensus(const std::vector<std::string_view>& sequences, bool from_end,
                                           int min_depth, double min_fraction);

struct Assembly {
    std::string sequence;
    std::int32_t reads = 0;  // sequences placed in the contig, the seed included
};

// Greedy assembly around a seed: repeatedly the unplaced sequence (in either
// orientation) with the longest overlap of at least min_overlap bases and
// identity of at least min_identity with the contig is added, extending it at
// either end, until none is left. The base of each column is the majority of the
// sequences placed; ties go to A, C, G, T in that order. Sequences are used in
// the order given (ties between equal overlaps go to the earlier one), so the
// result depends only on the input order.
[[nodiscard]] Assembly assemble_around(std::string_view seed, const std::vector<std::string_view>& sequences,
                                       int min_overlap, double min_identity);

}  // namespace hicx::sv

#endif  // HICX_SV_CONSENSUS_HPP
