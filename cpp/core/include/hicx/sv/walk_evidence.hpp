// Insertion evidence from molecule walks (hicFindInsertions --walks).
//
// A molecule walk table (format hicexplorer-walks, version 1, written by
// hicMoleculeWalks --outWalks) lists the segments of every molecule in walk order.
// A segment without alignment (status unplaced, sequence present) between unique
// segments is read sequence that the reference does not explain:
//   * full span: the unique segments on both sides lie on the same chromosome and
//     strand within `window` bp of each other (the flanks continue the reference
//     across the unplaced stretch). The end of the left flank is the left junction,
//     the start of the right flank the right junction (their offset is the target
//     site duplication, or a deletion), the unplaced sequence is the inserted
//     sequence,
//   * partial: the unplaced segment is contiguous on the read (edge `=`) with one
//     unique segment and the other side is no flank of the same locus (end of the
//     read or mate, a mapped segment elsewhere, a gap): one junction and the
//     sequence that follows it.
// Each junction is handed to the insertion finder as the same kind of evidence as a
// soft clip: the side of the junction, its position, the sequence in reference
// orientation and the duplicate key of the flank, so that clustering, consensus and
// library classification are those of the clip evidence.

#ifndef HICX_SV_WALK_EVIDENCE_HPP
#define HICX_SV_WALK_EVIDENCE_HPP

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/junction.hpp"

namespace hicx::sv {

struct WalkJunction {
    std::int32_t chrom = -1;  // ChromTable id
    std::int32_t pos = 0;     // last aligned base of the flank at the junction (0-based)
    char side = 'L';          // L: the sequence follows pos; R: the sequence precedes pos
    DedupKey dedup;           // outer ends of the flank as sequenced
};

struct WalkCandidate {
    std::int64_t molecule = -1;
    bool full_span = false;
    std::string seq;                    // unplaced bases in reference orientation
    std::vector<WalkJunction> junctions;  // full span: left then right; partial: one
};

struct WalkStats {
    std::int64_t molecules = 0;
    std::int64_t unplaced_segments = 0;  // unplaced segments with sequence of at least min_length
    std::int64_t full_span = 0;
    std::int64_t partial = 0;
};

// Reads a (gzip or plain) walk table and returns the candidates in file order.
// Throws std::runtime_error when the file is not a version 1 walk table.
// `in_region(chrom id, 0-based position)` decides whether a junction is used.
[[nodiscard]] std::vector<WalkCandidate> read_walk_candidates(
    const std::string& path, const ChromTable& chroms, std::int32_t window, std::int32_t min_length,
    const std::function<bool(std::int32_t, std::int64_t)>& in_region, WalkStats& stats);

}  // namespace hicx::sv

#endif  // HICX_SV_WALK_EVIDENCE_HPP
