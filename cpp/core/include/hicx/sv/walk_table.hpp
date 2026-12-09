// The molecule walk table written by hicMoleculeWalks --outWalks (format
// hicexplorer-walks, version 1; see docs/tools/hicMoleculeWalks.md).
//
// One row per segment of a walk. Besides the unique segments of the walk
// (walk.hpp) the table keeps the segments that the walk drops: aligned pieces
// with a mapping quality below --minMapq (status multi) and stretches of at
// least --minLength read bases without alignment (status unplaced). The unique
// segments, their edges and the junction calls are exactly those of the walk;
// the other segments are inserted at their read position.

#ifndef HICX_SV_WALK_TABLE_HPP
#define HICX_SV_WALK_TABLE_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "hicx/sv/walk.hpp"

namespace hicx::sv {

enum class SegmentStatus : char { Unique = 0, Multi = 1, Unplaced = 2 };

// One segment of one read (or mate) in the read frame of that read: qs and qe
// are positions on the read as sequenced, same_strand is the reference strand.
struct WalkItem {
    Segment seg;
    SegmentStatus status = SegmentStatus::Unique;
    std::int32_t unique_index = -1;  // unique: index in the walk of the read
    std::string alt;                 // XA text of the record, empty: none
    std::string seq;                 // unplaced: bases as sequenced, empty: not available
};

struct WalkTableOptions {
    std::int32_t min_mapq = 20;
    std::int32_t min_len = 20;
    std::int32_t min_event = 50;
    std::int32_t max_gap = 30;
    std::int32_t max_unplaced_seq = 10000;
};

// The items of one read in read order. `pieces` are all aligned pieces of the
// read in the read frame (any mapping quality; `alts` has one XA text per piece
// or is empty). Pieces with mapq >= min_mapq and length >= min_len are the unique
// segments; they are NOT merged here (the walk merges pieces that continue each
// other in the reference, an alignment broken at an indel or an insertion); the
// pieces of one merged walk segment carry its index as unique_index.
// `walk_uniques` is the number of segments of the walk of this read, checked
// against the merge. Pieces below min_mapq (length >= min_len) are multi.
// read_length < 0 when it is not known (Pore-C tables): then only gaps between
// segments are unplaced. `sequenced` is the read as sequenced, or nullptr.
void make_walk_items(const std::vector<Segment>& pieces, const std::vector<std::string>& alts,
                     std::size_t walk_uniques, std::int32_t read_length, const std::string* sequenced,
                     const WalkTableOptions& options, std::vector<WalkItem>& items);

// Appends the rows of one molecule. `first` are the items of the long read or
// of mate 1, `second` those of mate 2 (nullptr for a long read). `walk` is the
// walk of the molecule as the tool calls junctions on it (for a pair: the
// joined walk). edge_obs[i] is the batch-local index of the junction
// observation of the edge i of the walk, -1 for none; it is written to the
// junction column as "\x01<index>" for the caller to replace by the junction id.
void append_walk_rows(std::string& out, std::int64_t molecule, const std::string& read_name,
                      const std::vector<WalkItem>& first, const std::vector<WalkItem>* second, const Walk& walk,
                      const std::vector<std::int32_t>& edge_obs, const std::vector<std::string>& chrom_names,
                      const WalkTableOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_WALK_TABLE_HPP
