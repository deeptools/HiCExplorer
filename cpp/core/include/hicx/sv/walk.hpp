// Molecule walks: the ordered aligned pieces of one ligation molecule and the
// edges between consecutive pieces (hicMoleculeWalks).
//
// A ligation molecule can join more than two fragments. Its walk is the list of
// aligned pieces in the order of the molecule: for a Hi-C pair the pieces of
// read 1 in read order, then the pieces of read 2 in reverse order with the
// strand flipped (read 2 is sequenced from the other end of the molecule); for
// a long read the pieces of the read. Consecutive pieces are joined by an edge:
//
//   '~'  ligation: restriction site next to both ends in the reference, or a
//        ligation motif at the split point in the read
//   '='  genomic: contiguous on the read and not a ligation, a candidate
//        rearrangement junction
//   '|'  mate gap: the unsequenced middle of a Hi-C pair
//   '.'  read gap: pieces separated by unaligned read sequence
//   '*'  library: an edge to or from a node of a sequence library (a vector, a virus, a transposon)
//   '^'  fold-back: the next piece overlaps the previous one on the opposite
//        strand (inverted duplicate chimera of nanopore reads, or a hairpin)
//
// Pieces are hicx::sv::Segment. In a walk they are in the READ FRAME: qs and qe
// are positions on the read as it was sequenced (not on the SEQ field of the
// primary record), and same_strand is true for the reference + strand, so that
// leaving_breakend / entering_breakend of junction.hpp give the exit and the
// entry breakend of a piece in the direction of the walk.

#ifndef HICX_SV_WALK_HPP
#define HICX_SV_WALK_HPP

#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include "hicx/sv/junction.hpp"

namespace hicx::sv {

inline constexpr char kEdgeLigation = '~';
inline constexpr char kEdgeGenomic = '=';
inline constexpr char kEdgeMateGap = '|';
inline constexpr char kEdgeReadGap = '.';
inline constexpr char kEdgeFoldBack = '^';
inline constexpr char kEdgeLibrary = '*';  // to or from a library node (hicMoleculeWalks --library)

struct Walk {
    std::vector<Segment> segments;
    std::string edges;  // edges[i] joins segments[i] and segments[i + 1]
};

// Converts the pieces of read_segments (SEQ orientation of the primary record,
// same_strand relative to the primary) to the read frame. A read whose primary
// alignment is on the reverse strand is mirrored on read_length and its
// strands are swapped; a forward read is unchanged.
void to_read_frame(std::vector<Segment>& segments, std::int32_t read_length, bool primary_reverse);

// Keeps the pieces with mapq >= min_mapq and aligned query length >= min_len.
void filter_pieces(std::vector<Segment>& segments, std::int32_t min_mapq, std::int32_t min_len);

// Stable sort by query start (read order; ties keep the order given).
void sort_by_query_start(std::vector<Segment>& segments);

// The piece seen from the other end of the molecule: strand swapped, query
// coordinates negated and exchanged.
[[nodiscard]] Segment flipped(const Segment& s);

// Joins consecutive pieces that are contiguous in the reference (same
// chromosome and strand, the gap in walk direction strictly between
// -min_event and min_event): an alignment broken at an indel. The merged piece
// spans both; its query span is from the first start to the second end. When
// edge_values is given (one value per edge) the value of every edge that
// disappears in a merge is removed.
void merge_contiguous(std::vector<Segment>& segments, std::int32_t min_event,
                      std::vector<char>* edge_values = nullptr);

// Number of distinct loci: a piece starts a new locus unless an earlier locus
// is on its chromosome within 1000 bp of its start.
[[nodiscard]] std::int32_t count_loci(const std::vector<Segment>& segments);

// The next piece overlaps the previous one on the opposite strand.
[[nodiscard]] bool is_fold_back(const Segment& a, const Segment& b);

// Edge symbol between a and b. ligated() is only called for a pair that is
// contiguous on the read (|gap| <= max_gap) and not a fold-back.
template <class Ligated>
[[nodiscard]] char edge_symbol(const Segment& a, const Segment& b, std::int32_t max_gap, Ligated&& ligated) {
    const std::int32_t gap = b.qs - a.qe;
    if (std::abs(gap) > max_gap) {
        return kEdgeReadGap;
    }
    if (is_fold_back(a, b)) {
        return kEdgeFoldBack;
    }
    return ligated() ? kEdgeLigation : kEdgeGenomic;
}

// The walk of a Hi-C pair from the walks of read 1 and read 2 (each in read
// order, read frame): read 1, mate gap, read 2 reversed and flipped. When the
// last piece of read 1 and the first of the flipped read 2 are the same
// locus (same chromosome and strand, overlapping or within min_event) they are
// joined and the mate gap edge disappears.
[[nodiscard]] Walk join_mates(const Walk& read1, const Walk& read2, std::int32_t min_event);

// "chrom:start-end:strand" of a piece, appended to out.
void append_segment_text(std::string& out, const Segment& s, const std::string& chrom_name);
// The walk text: pieces joined by their edge symbols. chrom_names is indexed by
// the chromosome id of the segments. segments must not be empty.
void append_walk_text(std::string& out, const Walk& walk, const std::vector<std::string>& chrom_names);

// The junction observation of the genomic edge between segments[i] and
// segments[i + 1]: exit breakend of the first, entry breakend of the second,
// dedup key from the outer ends of the whole walk, gap 0. The breakends are NOT
// put in canonical order (the chromosome ids may be provisional). Returns false
// for a trivial edge (same chromosome, breakends closer than min_event).
[[nodiscard]] bool genomic_edge_observation(const std::vector<Segment>& segments, std::size_t i,
                                            std::int32_t min_event, JunctionObservation& out);

}  // namespace hicx::sv

#endif  // HICX_SV_WALK_HPP
