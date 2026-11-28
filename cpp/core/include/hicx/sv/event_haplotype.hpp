// The haplotype that carries a structural variant or small variant, assigned
// with Hi-C read pairs (hicStructuralVariantHaplotype).
//
// For every event the reads that carry it (alt reads) and the reads that span it
// without it (ref reads) are collected. Each such read pair votes for the
// haplotype whose alleles it carries at phased SNVs, on the read itself and on
// its mate; the mate is a ligation partner that can lie megabases away, which
// is a linkage that WGS pairs and long reads do not give.
//
// A junction between chromosomes or more than 1 Mb apart also gets contact
// votes: read pairs that join the retained windows (50 kb) of its two
// breakends come from the derivative chromosome, so the alleles on the reads of
// one side name the homolog that carries the junction.
//
// Votes are counted per phase block of the event chromosome. The event is
// assigned in the block with the most votes; the ref reads of that block should
// point to the other haplotype for a heterozygous event.

#ifndef HICX_SV_EVENT_HAPLOTYPE_HPP
#define HICX_SV_EVENT_HAPLOTYPE_HPP

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct HaplotypeOptions {
    std::string bam;          // paired Hi-C BAM with mate fields, duplicates flagged, indexed
    std::string phased_vcf;
    std::string junctions;    // hicFindJunctions table, optional
    std::string events_vcf;   // indels, ITDs, SNVs, optional
    std::int32_t min_support = 5;  // junctions: minimum support_dedup
    std::int32_t top = 0;          // junctions: only the first n kept (0: all)
    std::int32_t min_bq = 20;
    std::int32_t min_votes = 3;    // alt votes in the block needed for a cis/trans call
    bool far_only = false;         // vote only with sites >= 10 kb from the event
    bool holdout = false;          // hide the event positions from the phased sites
    unsigned int threads = 1;
    // Search modes and resources (docs/sv_resources_spec.md section 6); all empty: the default run.
    // restrict: events (junctions: both breakends, a junction counts when one of them lies in an
    // interval; VCF records: their position) outside the intervals are skipped; relax: all events,
    // the column in_region marks them.
    SelectionRequest selection;           // --regionsFile, --problemFile, --resources, --resourceDir, --species
    std::string regions_mode = "restrict";
    std::int32_t region_min_support = 0;  // > 0: a junction with a breakend in an interval needs min(min_support, this)
};

enum class EventKind { Breakend, Indel, Snv };

struct HaplotypeEvent {
    std::string id;
    std::string chrom;
    std::int64_t pos = 0;  // 0-based
    EventKind kind = EventKind::Snv;
    // Breakend: its side and the partner breakend.
    char side = 'L';
    bool has_partner = false;
    std::string partner_chrom;
    std::int64_t partner_pos = 0;
    char partner_side = 'L';
    // Indel and SNV: VCF alleles.
    std::string ref;
    std::string alt;
    bool in_region = false;   // the event (a breakend: or its partner) lies in an interval
    bool in_problem = false;  // ... in a problem region
};

struct HaplotypeRow {
    std::string id;
    std::string chrom;
    std::int64_t pos = 0;  // 1-based
    std::string kind;
    std::int64_t alt_reads = 0;
    std::int64_t ref_reads = 0;
    std::optional<std::int64_t> block;
    std::int64_t alt_h1 = 0;
    std::int64_t alt_h2 = 0;
    std::int64_t alt_far = 0;
    std::string p = "NA";
    std::string hap = "NA";
    std::int64_t ref_h1 = 0;
    std::int64_t ref_h2 = 0;
    std::string ref_consistent = "NA";
    std::int64_t contact_pairs = 0;
    std::int64_t ct_h1 = 0;
    std::int64_t ct_h2 = 0;
    bool in_region = false;
    bool in_problem = false;
};

struct HaplotypeResult {
    std::vector<HaplotypeRow> rows;
    std::int32_t min_votes = 3;
    std::size_t skipped_genotypes = 0;
    bool region_column = false;           // intervals given: column in_region
    bool problem_column = false;          // problem regions given: column in_problem_region
    std::size_t skipped_outside = 0;      // restrict: events outside the intervals
    std::vector<std::string> messages;    // log lines of the resource selection
};

// The events of a hicFindJunctions table (both breakends of each call) and of a
// VCF (one event per record, first ALT).
// With `regions` and lowered_support > 0 a junction with a breakend in an interval needs only
// min(min_support, lowered_support) deduplicated reads.
[[nodiscard]] std::vector<HaplotypeEvent> junction_events(const std::string& path, std::int32_t min_support,
                                                         std::int32_t top, const RegionSet* regions = nullptr,
                                                         std::int32_t lowered_support = 0);
[[nodiscard]] std::vector<HaplotypeEvent> vcf_events(const std::string& path);

[[nodiscard]] HaplotypeResult assign_haplotypes(const HaplotypeOptions& options);

// Header, one line per event, then the cis/trans block of the prototype.
[[nodiscard]] std::string format_haplotype_table(const HaplotypeResult& result);

}  // namespace hicx::sv

#endif  // HICX_SV_EVENT_HAPLOTYPE_HPP
