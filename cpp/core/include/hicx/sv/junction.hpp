// Breakends, junction observations and their clustering.
//
// Breakend side convention. A junction joins two reference positions that are
// adjacent on the sample's genome but not on the reference. A breakend is
// (chrom, pos, side): side 'L' means the retained piece of the read lies to
// the LEFT of pos (the junction follows pos, pos is the last retained base),
// side 'R' that it lies to the RIGHT (the junction precedes pos, pos is the
// first retained base). For two consecutive segments a, b of a read:
//
//   a ends the left piece:   a on the primary strand -> (a.chrom, a.re - 1, L)
//                            a on the other strand   -> (a.chrom, a.rs,     R)
//   b starts the right piece: b on the primary strand -> (b.chrom, b.rs,     R)
//                            b on the other strand   -> (b.chrom, b.re - 1, L)
//
// A junction is the unordered pair of its breakends, stored with the smaller
// one first (chromosome name, position, side with L < R). Its type follows
// from the two sides: L,R a deletion-like junction, R,L duplication-like, equal
// sides inversion-like, different chromosomes interchromosomal.
//
// An observation is one read's evidence: the junction, a DedupKey (the outer
// mapped ends of the whole molecule, so that PCR duplicates collapse to one
// molecule) and the gap between the two pieces on the read (positive: inserted
// bases, negative: microhomology).

#ifndef HICX_SV_JUNCTION_HPP
#define HICX_SV_JUNCTION_HPP

#include <cstdint>
#include <string>
#include <tuple>
#include <vector>

#include "hicx/sv/alignment.hpp"
#include "hicx/sv/chrom_table.hpp"

namespace hicx::sv {

struct Breakend {
    std::int32_t chrom = -1;
    std::int32_t pos = 0;
    char side = 'L';
    friend bool operator<(const Breakend& a, const Breakend& b) {
        return std::tie(a.chrom, a.pos, a.side) < std::tie(b.chrom, b.pos, b.side);
    }
    friend bool operator==(const Breakend& a, const Breakend& b) {
        return std::tie(a.chrom, a.pos, a.side) == std::tie(b.chrom, b.pos, b.side);
    }
};

// Breakend where the walk leaves segment a / enters segment b (see above).
[[nodiscard]] Breakend leaving_breakend(const Segment& a);
[[nodiscard]] Breakend entering_breakend(const Segment& b);

// The breakend pair in canonical (sorted) order.
struct BreakendPair {
    Breakend first;
    Breakend second;
};
[[nodiscard]] BreakendPair canonical_pair(const Breakend& a, const Breakend& b);

enum class JunctionType { Interchromosomal, DeletionLike, DuplicationLike, InversionLike };
[[nodiscard]] JunctionType classify(const BreakendPair& junction);
[[nodiscard]] const char* junction_type_name(JunctionType type);

// Outer ends of a molecule: (chrom, outer position) of the first piece in read
// order, (chrom, outer position) of the last piece. For a junction found by
// clip realignment: (chrom of the read, its 1-based start, "clip" chromosome id,
// strand flag), the same shape, so both kinds can be compared and clustered.
struct DedupKey {
    std::int32_t chrom1 = -1;
    std::int64_t pos1 = 0;
    std::int32_t chrom2 = -1;
    std::int64_t pos2 = 0;
    friend bool operator<(const DedupKey& a, const DedupKey& b) {
        return std::tie(a.chrom1, a.pos1, a.chrom2, a.pos2) < std::tie(b.chrom1, b.pos1, b.chrom2, b.pos2);
    }
    friend bool operator==(const DedupKey& a, const DedupKey& b) {
        return std::tie(a.chrom1, a.pos1, a.chrom2, a.pos2) == std::tie(b.chrom1, b.pos1, b.chrom2, b.pos2);
    }
};

// Dedup key of a split read from its segments in read order (non-empty).
[[nodiscard]] DedupKey molecule_ends(const std::vector<Segment>& segments);

// Evidence on how unambiguous the read is placed, filled only when the caller is
// asked for it (hicFindJunctions --uniqueness): the smaller MAPQ of the two pieces,
// the number of alternative placements (XA tag) of the primary record, and the
// DUST score of the more repetitive piece times three (saturating at 255).
struct JunctionObservation {
    BreakendPair junction;
    DedupKey dedup;
    std::int32_t gap = 0;
    std::uint8_t mapq_min = 0;
    std::uint8_t xa_count = 0;
    std::uint8_t dust3 = 0;
    // Hash of the read name (0: unknown). When set, observations of one read name are one molecule in
    // cluster_junctions: a pair whose two mates read the same junction counts once.
    std::uint64_t name_hash = 0;
    // Sequence mode (hicFindJunctions --library): the library element (index of the record) that the read piece
    // retained at breakend 1 / breakend 2 of `junction` matches, -1: none or not asked.
    std::int32_t label1 = -1;
    std::int32_t label2 = -1;
};

struct JunctionCluster {
    BreakendPair junction;       // the most frequent position of each breakend
    std::int32_t support_dedup = 0;   // distinct molecules
    std::int32_t support_reads = 0;   // observations
    std::int32_t gap = 0;             // most frequent gap
    std::int32_t partners_first = 0;  // clusters sharing the breakend's 50 bp bin
    std::int32_t partners_second = 0;
    // Uniqueness evidence of the members (observations, duplicates included); zero
    // unless the observations carry it.
    std::int32_t mapq_best = 0;       // largest per-read minimum MAPQ of the two pieces
    std::int32_t xa_reads = 0;        // members whose primary record has XA alternatives
    std::int32_t dust3_sum = 0;       // sum of the per-read DUST scores times three
    std::int32_t unique_reads = 0;    // members without XA alternatives and with minimum MAPQ >= unique_mapq
    // Sequence mode: the library element most members have at the breakend (ties: the lower index), -1 when no
    // member has one, and the number of members that have it.
    std::int32_t label1 = -1, label2 = -1;
    std::int32_t label1_reads = 0, label2_reads = 0;
};

// Groups observations of one chromosome pair and one pair of sides whose two
// positions are both within `tolerance` bp of the first (lowest) member of the
// group, greedily from the lowest position. Groups are returned in the order of
// first occurrence of their (chrom, side, chrom, side) key in `observations`,
// inside a key from the lowest position. Partner counts are not filled.
[[nodiscard]] std::vector<JunctionCluster> cluster_junctions(
    const std::vector<JunctionObservation>& observations, std::int32_t tolerance,
    std::int32_t unique_mapq = 30);

// Clusters with their members, for tools that need to know which observations
// formed a call (hicMoleculeWalks).
struct LinkedClusters {
    std::vector<JunctionCluster> clusters;
    std::vector<std::vector<std::int32_t>> members;  // indices into the observations, in cluster order
};

// Single linkage variant of cluster_junctions, for breakends that scatter by
// more than `tolerance` around the true junction (long reads). Observations of
// one (chrom, side, chrom, side) key are sorted by (position 1, position 2,
// index); from the lowest unused one a group grows over the following ones
// while position 1 is at most `tolerance` beyond the last member added, and
// position 2 lies within `tolerance` of the range of position 2 of the members
// so far. The cluster's positions are the most frequent ones. Here
// support_dedup counts the distinct DedupKeys of the members (the outer ends
// of the molecule alone), support_reads the members, gap is the most frequent
// gap; partner counts are not filled. Clusters come in the order of first
// occurrence of their key, inside a key in order of formation.
[[nodiscard]] LinkedClusters cluster_junctions_single_linkage(
    const std::vector<JunctionObservation>& observations, std::int32_t tolerance);

// Fills partners_first/second: the number of clusters (before any support
// filter) that have a breakend on the same chromosome in the same 50 bp bin.
// Genomic breakends have one or two partners, ligation and repeat hubs many.
void count_partners(std::vector<JunctionCluster>& clusters);

}  // namespace hicx::sv

#endif  // HICX_SV_JUNCTION_HPP
