// The aligned segment model of the read level structural variant code.
//
// A read that spans a rearrangement is aligned in pieces: the primary record
// and the hits listed in its SA tag. Each piece is a Segment:
//
//   * qs, qe  the span of the piece on the read, 0-based half open, in the
//             orientation of the SEQ field of the PRIMARY record (a piece on
//             the other strand has its CIGAR coordinates mirrored),
//   * chrom, rs, re  the reference span, 0-based half open,
//   * same_strand    the piece is on the strand of the primary record, i.e.
//             its reference strand equals the primary's reference strand
//             relation (true for the primary itself).
//
// Segments are ordered by (qs, qe, chrom, rs, re, same_strand, mapq), which is
// read order. Consecutive segments are joined by a junction whose breakends
// follow the side convention of breakend.hpp.

#ifndef HICX_SV_ALIGNMENT_HPP
#define HICX_SV_ALIGNMENT_HPP

#include <cstdint>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "hicx/bam_file.hpp"
#include "hicx/sv/chrom_table.hpp"

namespace hicx::sv {

struct Segment {
    std::int32_t qs = 0;
    std::int32_t qe = 0;
    std::int32_t chrom = -1;  // ChromTable id
    std::int64_t rs = 0;
    std::int64_t re = 0;
    bool same_strand = true;
    std::int32_t mapq = 0;

    [[nodiscard]] std::int32_t query_length() const noexcept { return qe - qs; }
    friend bool operator<(const Segment& a, const Segment& b) {
        return std::tie(a.qs, a.qe, a.chrom, a.rs, a.re, a.same_strand, a.mapq) <
               std::tie(b.qs, b.qe, b.chrom, b.rs, b.re, b.same_strand, b.mapq);
    }
};

// What a CIGAR covers: leading clip (soft or hard) length, aligned query bases
// (M I = X), reference bases (M D N = X).
struct CigarExtent {
    std::int32_t lead = 0;
    std::int64_t query_length = 0;
    std::int64_t reference_length = 0;
};

[[nodiscard]] CigarExtent cigar_extent(const std::vector<CigarElement>& cigar);

// CIGAR text ("100M50S") into elements. Throws std::runtime_error when the
// text has no element.
void parse_cigar_text(std::string_view text, std::vector<CigarElement>& out);

// One hit of the SA tag (rname,pos,strand,CIGAR,mapQ,NM;), pos 0-based.
struct SaHit {
    std::string_view chrom;
    std::int64_t pos = 0;
    char strand = '+';
    std::string_view cigar;
    std::int32_t mapq = 0;
};

// The hits of an SA tag text; empty entries are skipped. Throws
// std::runtime_error on a hit that does not have six fields.
void parse_sa(std::string_view sa, std::vector<SaHit>& out);

// One hit of the BWA XA tag (rname,+pos,CIGAR,NM;), pos 0-based.
struct XaHit {
    std::string_view chrom;
    std::int64_t pos = 0;
    char strand = '+';
    std::string_view cigar;
    std::int32_t nm = 0;
};
void parse_xa(std::string_view xa, std::vector<XaHit>& out);

// The fields of a primary record the segment model needs.
struct PrimaryAlignment {
    std::int32_t chrom = -1;  // ChromTable id
    std::int64_t pos = 0;     // 0-based leftmost
    bool reverse = false;
    std::int32_t mapq = 0;
    std::int32_t seq_length = 0;
    const std::vector<CigarElement>* cigar = nullptr;
};

// The aligned pieces of a read in read order: the primary alignment and its SA
// hits, queries in SEQ orientation. Scratch vectors are reused by the caller.
// Throws std::runtime_error on an SA hit with a reference missing from the
// table or a malformed field.
//
// sort = false keeps the order primary first, then the SA hits as listed (for
// callers that order the pieces themselves, e.g. stably by query start).
void read_segments(const PrimaryAlignment& primary, std::string_view sa, const ChromTable& chroms,
                   std::vector<Segment>& out, std::vector<SaHit>& sa_scratch,
                   std::vector<CigarElement>& cigar_scratch, bool sort = true);

// Reverse complement as the prototype does it: A, C, G, T, N complemented, every
// other letter kept, then reversed.
[[nodiscard]] std::string reverse_complement_acgtn(std::string_view text);

}  // namespace hicx::sv

#endif  // HICX_SV_ALIGNMENT_HPP
