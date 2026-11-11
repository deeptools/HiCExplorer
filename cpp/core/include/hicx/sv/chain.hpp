// Rearrangement chains from junction calls (hicChainSV).
//
// Two junctions J1 = (A | X) and J2 = (Y | B) are linked through the reference
// segment between X and Y when X and Y lie on the same chromosome, face each
// other (X side R: the sequence continues to the right of X; Y side L: it
// continues to the left of Y; X < Y) and the segment is shorter than
// max_segment. The derivative chromosome then reads A - [X..Y] - B. A segment
// of at most `templated` bp is a templated insertion.
//
// Every link is scored with Hi-C contacts between the retained windows (50 kb)
// of the outer breakends A and B, against the mean of the same window shifted by
// 2, 3 and 4 window lengths to either side: in the derivative A and B are |X-Y|
// apart, in the reference they need not be close. A link needs an enrichment of
// at least min_enrich, enough contacts and at least min_expected times the cis
// contacts of A at the segment length. When A and B are already within 4 windows
// in the reference the contacts cannot decide: such links are kept only for
// segments of at least 50 bp and are marked uninformative. A breakend is used by
// at most one link (informative links first, best enrichment first; equal
// enrichments in the order the candidates are generated). Linked junctions are
// then followed into chains.

#ifndef HICX_SV_CHAIN_HPP
#define HICX_SV_CHAIN_HPP

#include <cstdint>
#include <string>
#include <vector>

namespace hicx::sv {

struct ChainOptions {
    std::string contact_bam;  // paired, deduplicated Hi-C BAM with mate fields, indexed
    std::vector<std::string> calls;  // hicFindJunctions tables
    std::int32_t min_support = 3;
    std::int64_t max_segment = 10'000'000;
    std::int64_t templated = 5'000;
    double min_enrich = 2.0;
    std::int64_t min_contacts = 5;
    double min_expected = 0.25;
    unsigned int threads = 1;
};

struct ChainResult {
    std::string links_table;
    std::string chains_table;
    std::size_t junctions = 0;
    std::size_t candidates = 0;
    std::size_t links = 0;
    std::size_t chains = 0;
};

[[nodiscard]] ChainResult chain_junctions(const ChainOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_CHAIN_HPP
