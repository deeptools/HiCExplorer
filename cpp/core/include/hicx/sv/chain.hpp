// Rearrangement chains from junction calls (hicChainStructuralVariants).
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
//
// Molecule evidence (optional): two junctions seen on one ligation molecule lie
// on one rearranged allele. The junction pairs (or the walks) of hicMoleculeWalks
// are matched to the calls by breakend position and side; a candidate whose two
// junctions share at least min_pair_molecules molecules (with the segment between
// them inside the candidate segment) is linked by molecules, with or without
// contact evidence. The contact BAM is then optional.

#ifndef HICX_SV_CHAIN_HPP
#define HICX_SV_CHAIN_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct ChainOptions {
    std::string contact_bam;  // paired, deduplicated Hi-C BAM with mate fields, indexed; empty with molecule evidence
    std::vector<std::string> calls;  // hicFindJunctions tables
    std::int32_t min_support = 3;
    std::int64_t max_segment = 10'000'000;
    std::int64_t templated = 5'000;
    double min_enrich = 2.0;
    std::int64_t min_contacts = 5;
    double min_expected = 0.25;
    unsigned int threads = 1;
    // Search modes and resources (docs/sv_resources_spec.md section 6); all empty: the default run.
    // restrict: a chain is kept (with its links) when one of its calls has a breakend in an interval;
    // relax: all chains, the column in_region marks them.
    SelectionRequest selection;           // --regionsFile, --problemFile, --resources, --resourceDir, --species
    std::string regions_mode = "restrict";
    std::int32_t region_min_support = 0;  // > 0: min_support and min_contacts are min(value, this) for a call with a breakend in an interval
    // Molecule evidence.
    std::vector<std::string> junction_pairs;      // PREFIX.junction_pairs.tsv of hicMoleculeWalks
    std::vector<std::string> walks;               // walk tables (WALKS_FORMAT.md, version 1)
    std::vector<std::string> molecule_junctions;  // PREFIX.junctions.tsv per input (pairs first, then walks); empty: derived from the file name
    std::int64_t min_pair_molecules = 2;
    std::int64_t match_tolerance = 20;
};

struct ChainResult {
    std::string links_table;
    std::string chains_table;
    std::size_t junctions = 0;
    std::size_t candidates = 0;
    std::size_t links = 0;
    std::size_t chains = 0;
    bool region_column = false;
    bool problem_column = false;
    std::size_t chains_outside = 0;      // restrict: chains that were left out
    std::vector<std::string> messages;   // log lines of the resource selection
    // With molecule evidence: the links by kind of evidence.
    std::size_t links_contacts = 0;
    std::size_t links_molecules = 0;
    std::size_t links_both = 0;
    std::size_t links_uninformative = 0;
    bool molecule_evidence = false;
};

[[nodiscard]] ChainResult chain_junctions(const ChainOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_CHAIN_HPP
