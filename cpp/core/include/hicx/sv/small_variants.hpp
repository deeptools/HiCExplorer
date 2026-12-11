// Small indels and tandem duplications (about 3 bp to 1 kb) from Hi-C reads
// (hicFindSmallVariants).
//
// Below the size where the aligner splits a read (SA tag), an event appears as
//   * an insertion or deletion inside one alignment (CIGAR I / D), or
//   * a soft clip at the event boundary whose bases continue elsewhere in the
//     local reference: after a gap (deletion) or before the clip point (tandem
//     duplication, ITD). A clip whose bases match nothing nearby is an
//     insertion of unknown sequence (type INS?).
// Clips at a Hi-C ligation junction (a ligation motif within +-10 bp of the
// clip point in the read) are skipped. Events are keyed by (type, start,
// length), the supporting molecules are collapsed by their outer read ends, and
// the allele fraction is the share of molecules whose read contains the
// mutant junction 20-mer among those that contain the mutant or the reference
// 20-mer around the event.
//
// The BAM must be coordinate sorted and indexed. The work is cut into tasks of
// at most chunk_bp reference bases per region and merged in region and
// position order, so the output is byte-identical for every thread count.

#ifndef HICX_SV_SMALL_VARIANTS_HPP
#define HICX_SV_SMALL_VARIANTS_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct SmallVariantOptions {
    std::string bam;
    std::string reference;             // indexed FASTA
    std::string enzyme = "arima";
    std::vector<std::string> regions;  // samtools syntax; empty: every reference of the header
    std::int32_t min_length = 3;
    std::int32_t min_support = 2;      // distinct molecules
    unsigned int threads = 4;
    std::int64_t chunk_bp = 8'000'000;
    // --assay microc (Micro-C, Omni-C): the clips of a read are told from ligations by exact
    // recurrence over independent molecules (microc.hpp). The enzyme is ignored; the
    // events that rest on a clip (not on a CIGAR insertion or deletion of one alignment)
    // keep their clip molecules only when the position pair recurs more often than the
    // distance dependent ligation null predicts. INS? events (a clip that matches nothing
    // nearby) are not reported.
    std::string assay = "hic";
    // --assay hic: count the supporting molecules by read pair (a pair whose two mates carry the event counts
    // once). false: the outer ends of one mate (the counting of the first version of the tool).
    bool pair_count = true;
    std::int32_t min_exact_molecules = 3;
    double assay_fdr = 0.01;
    std::int32_t null_window = 1000;
    bool null_heldout = true;
    // Search modes and resources (docs/sv_resources_spec.md); all empty: the default search.
    SelectionRequest selection;             // --regionsFile, --problemFile, --resources, --resourceDir, --species
    std::string regions_mode = "restrict";  // restrict: only the intervals; relax: genome wide, support lowered
    bool drop_problem_regions = false;      // events in problem regions are removed instead of marked
    std::int32_t region_min_support = 0;    // > 0: min_support is min(min_support, this) for an event starting in an interval
};

struct SmallVariantCall {
    std::string chrom;
    std::int64_t start = 0;  // 0-based
    std::string type;        // DEL, DUP, INS, INS?
    std::int64_t length = 0;
    std::string ins_seq;     // INS only
    std::int64_t support = 0;
    std::int64_t cigar_reads = 0;
    std::int64_t clip_reads = 0;
    std::int64_t ref_reads = 0;  // molecules with the reference 20-mer
    std::int64_t mut_reads = 0;  // molecules with the mutant 20-mer
    std::string flag;            // "ligation_fillin?" or empty
    // --assay microc only
    std::int64_t clip_molecules = 0;  // exact molecules of the clip evidence (read pairs)
    double expected = 0;
    double p = 1;
    double q = 1;
    std::string assay_class;          // genomic, uncertain, ligation, or cigar (no clip evidence)
    bool in_region = false;           // the event starts in an interval
    bool in_problem_region = false;   // the event starts in a problem region
    // DUP only (support columns, no filter): see dup_support in small_variants.cpp
    bool has_dup_support = false;
    std::int64_t outward_pairs = 0;   // molecules: pairs inside [start - 50, end + 50] facing outward
    double copy_ratio = -1;           // reads inside [start, end) over the mean of the two flanks of the same length; < 0: none
};

struct SmallVariantResult {
    std::vector<SmallVariantCall> calls;  // by decreasing support, ties in order of first appearance
    bool microc = false;                  // the table has the --assay microc columns
    std::string null_curve_text;          // --assay microc
    bool region_column = false;           // in_region: intervals given
    bool problem_column = false;          // in_problem_region: problem regions given
    std::vector<std::string> messages;    // log lines of the resource selection
};

[[nodiscard]] SmallVariantResult call_small_variants(const SmallVariantOptions& options);

// Header line and one tab separated line per call.
[[nodiscard]] std::string format_small_variant_table(const SmallVariantResult& result);

}  // namespace hicx::sv

#endif  // HICX_SV_SMALL_VARIANTS_HPP
